"""Сравнение сеточных схем на тестах Торо и энтропийной волне."""
import argparse
import csv
from math import log2
from pathlib import Path
import subprocess
import tomllib

from plot_toro import LABELS, SCHEME_NAMES, TITLES, PdfPages, plt, read_case

ROOT = Path(__file__).resolve().parent
SCHEMES = tuple(SCHEME_NAMES)
STYLES = ("--", "-.", "-")
FIELDS = ("density", "velocity", "pressure", "internal_energy")
CFLS = (.3, .4, .5, .55, .6, .65, .7, .75, .8, .9, 1., 1.1)
SIZES = (100, 200, 400, 800, 1600)
TESTS = range(1, 6)
METRICS = ("final_time", "epsilon_n", "tv_numerical", "tv_exact", "tv_plus",
           "replacements", "status", "error")


def config_text(problem, count, scheme=None, cfl=None):
    """Создаёт TOML для точного профиля или сеточного расчёта задачи Торо."""
    domain, initial = problem["domain"], problem["initials"]
    count_key = "cells" if scheme else "points"
    method = "finite_volume" if scheme else "exact_riemann"
    text = f"""config_version = {4 if scheme else 3}
[problem]
type = "euler_1d"
[parameters]
gamma = {problem["parameters"]["gamma"]}
[domain]
x = {domain["x"]}
t = {domain["t"]}
[grid]
{count_key} = {count}
[initials]
type = "{initial['type']}"
"""
    if initial["type"] == "riemann":
        text += f'discontinuity = {initial["discontinuity"]}\n'
        for side in ("left", "right"):
            text += f"\n[initials.{side}]\n"
            for key, value in initial[side].items():
                text += f"{key} = {value}\n"
    if scheme:
        for side in ("left", "right"):
            boundary = problem.get("boundaries", {}).get(side, {}).get("type", "transmissive")
            text += f'\n[boundaries.{side}]\ntype = "{boundary}"\n'
    text += f'\n[solver]\nmethod = "{method}"\n'
    if scheme:
        text += f'scheme = "{scheme}"\ncfl = {cfl}\n'
    if problem["solver"].get("exact"):
        text += "\n[solver.exact]\n"
        for key, value in problem["solver"]["exact"].items():
            text += f"{key} = {value}\n"
    return text


def run(cli, config, directory):
    directory.parent.mkdir(parents=True, exist_ok=True)
    path = directory.parent / f"{directory.name}.toml"
    path.write_text(config, encoding="utf-8")
    result = subprocess.run([cli, path, "--output-dir", directory], capture_output=True, text=True)
    metadata = directory / "run.txt"
    meta = dict(line.split("=", 1) for line in metadata.read_text().splitlines()) if metadata.exists() else {}
    if result.returncode:
        error = result.stderr.strip()
        meta["error"] = meta.get("error") or error
        if not meta.get("status") or "basic_ios" in error or "iostream" in error:
            meta["status"] = "input_or_io_error"
    return meta


def numerical(cli, directory, problem, scheme, cells, cfl):
    meta = run(cli, config_text(problem, cells, scheme, cfl), directory)
    return {"scheme": scheme, "cells": cells, "cfl": cfl,
            **{key: meta.get(key, "") for key in METRICS}}


def exact(cli, directory, problem, points=4000):
    meta = run(cli, config_text(problem, points), directory)
    if meta.get("status") != "complete":
        raise RuntimeError(f"{directory}: {meta.get('error')}")
    return read_case(directory)


def save_table(path, rows, fields=None):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def save_plot(fig, path):
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def convergence_orders(rows):
    for coarse, fine in zip(rows, rows[1:]):
        if coarse["status"] == fine["status"] == "complete":
            ea, eb = float(coarse["epsilon_n"]), float(fine["epsilon_n"])
            if min(ea, eb) > 0:
                coarse["order_to_2n"] = log2(ea / eb)


def fronts(reference, all_edges=False):
    meta = reference.meta
    x0, elapsed = float(meta["x0"]), reference.times[-1] - reference.times[0]
    jump = []
    edges = []
    for side, first, second in (("left", "left_rho", "rho_star_left"),
                                ("right", "rho_star_right", "right_rho")):
        head = x0 + elapsed * float(meta[f"{side}_head"])
        tail = x0 + elapsed * float(meta[f"{side}_tail"])
        edges.extend((head, tail))
        if meta[f"{side}_type"] == "shock":
            jump.append((f"{side}_shock", head, float(meta[first]), float(meta[second])))
    contact = x0 + elapsed * float(meta["contact"])
    left, right = float(meta["rho_star_left"]), float(meta["rho_star_right"])
    if abs(left - right) > 1e-10 * max(left, right):
        jump.append(("contact", contact, left, right))
        edges.append(contact)
    return sorted(set(edges)) if all_edges else jump


def smear(case, reference):
    # 10–90% точного скачка. Берём только окрестность одной волны.
    x, density = case.x, case.values["density"][-1]
    edges = fronts(reference, all_edges=True)
    for name, x_wave, rho_left, rho_right in fronts(reference):
        previous = max((edge for edge in edges if edge < x_wave), default=2*x[0] - x_wave)
        following = min((edge for edge in edges if edge > x_wave), default=2*x[-1] - x_wave)
        lo, hi = (previous + x_wave)/2, (following + x_wave)/2
        window = (lo <= x) & (x <= hi)
        xs, ys = x[window], (density[window] - rho_left)/(rho_right - rho_left)
        crossings = []
        for level in (.1, .9):
            candidates = [a + (level-c)*(b-a)/(d-c) for a, b, c, d in
                          zip(xs, xs[1:], ys, ys[1:]) if c <= level < d]
            if candidates:
                crossings.append(min(candidates, key=lambda point: abs(point - x_wave)))
        band = crossings if len(crossings) == 2 and crossings[0] < crossings[1] else None
        yield name, x_wave, band


def draw_profiles(index, reference, runs, path, window=None):
    """Строит четыре профиля точного решения и трёх сеточных схем."""
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, layout="constrained")
    fig.suptitle(f"Торо {index}. {TITLES[index]} · N = 200 · CFL = 0,45 · t = {reference.times[-1]:g}")
    for field, ax in zip(FIELDS, axes.flat):
        profiles = [(reference, "Точное", "k-")]
        profiles += [(case, SCHEME_NAMES[scheme], style) for scheme, style, case in zip(SCHEMES, STYLES, runs)]
        for case, label, style in profiles:
            x, values = case.x, case.values[field][-1]
            if window:
                inside = (window[0] <= x) & (x <= window[1])
                x, values = x[inside], values[inside]
            ax.plot(x, values, style, label=label)
        for edge in fronts(reference, all_edges=True):
            if not window or window[0] <= edge <= window[1]:
                ax.axvline(edge, color=".8", lw=.7)
        ax.set(title=LABELS[field], xlim=window, xlabel="x")
        ax.grid(alpha=.2)
    axes[0, 0].legend(fontsize=8)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    return fig


def part2(cli, problems, output):
    metrics, widths = [], []
    with PdfPages(output / "toro-comparison.pdf") as pdf:
        for index, problem in problems.items():
            directory = output / f"toro_{index}"
            reference = exact(cli, directory / "exact", problem)
            cases = []
            for scheme in SCHEMES:
                run_dir = directory / scheme
                result = numerical(cli, run_dir, problem, scheme, 200, .45)
                metrics.append({"test": index, **result})
                case = read_case(run_dir)
                dx = case.x[1] - case.x[0]
                for wave, x_wave, band in smear(case, reference):
                    widths.append({"test": index, "scheme": scheme, "wave": wave, "x": x_wave,
                                   "width_cells": (band[1] - band[0])/dx if band else "",
                                   "status": "measured" if band else "unresolved_in_window"})
                if not fronts(reference):
                    widths.append({"test": index, "scheme": scheme, "wave": "", "x": "",
                                   "width_cells": "", "status": "no_shock_or_density_jump"})
                cases.append(case)
            fig = draw_profiles(index, reference, cases, directory / "profiles.png")
            pdf.savefig(fig)
            plt.close(fig)
            if index in (2, 5):
                if index == 2:
                    center = float(reference.meta["x0"])
                    window = center - .085, center + .085
                else:
                    shock = min(fronts(reference), key=lambda wave: wave[1])[1]
                    window = shock - .05, shock + .1
                plt.close(draw_profiles(index, reference, cases, directory / "detail.png", window))
    save_table(output / "density_metrics.csv", metrics)
    save_table(output / "widths.csv", widths)


def part3(cli, problems, output):
    rows, limits = [], []
    for index, problem in problems.items():
        folder = output / f"toro_{index}"
        print(f"CFL: Торо {index}", flush=True)
        reference = exact(cli, folder / "exact", problem) if index != 5 else None
        for n in ((400,) if index == 5 else (200, 400, 800)):
            for scheme in SCHEMES:
                directory = folder / str(n) / scheme
                runs = [numerical(cli, directory / f"{cfl:g}", problem, scheme, n, cfl)
                        for cfl in CFLS]
                for row in runs:
                    row["admissible"] = ("" if index == 5 else row["status"] == "complete"
                                         and float(row["tv_plus"]) <= .02*float(row["tv_exact"]))
                    rows.append({"test": index, **row})
                if index == 5:
                    continue
                selected = [i for i, row in enumerate(runs) if row["admissible"]]
                maximum = selected[-1] if selected else None
                next_cfl = CFLS[maximum+1] if maximum is not None and maximum+1 < len(CFLS) else ""
                limits.append({"test": index, "cells": n, "scheme": scheme,
                               "cfl_max": CFLS[maximum] if selected else "", "next_cfl": next_cfl,
                               "at_upper_bound": maximum == len(CFLS)-1})
                if not selected:
                    continue
                fig, ax = plt.subplots()
                ax.plot(reference.x, reference.values["density"][-1], color="black", label="Точное при t_out")
                for row in runs[maximum:maximum+2]:
                    cfl = row["cfl"]
                    if row["status"] == "complete":
                        case = read_case(directory / f"{cfl:g}")
                        ax.plot(case.x, case.values["density"][-1], ls="--", label=f"CFL={cfl:g}")
                    elif row["status"] == "failed":
                        # В текущем CLI при сбое сохраняется время, а не последний принятый слой.
                        # Повтор до этого времени выгружает слой без изменения сетки и CFL.
                        replay_problem = {**problem, "domain": {**problem["domain"],
                                          "t": [problem["domain"]["t"][0], float(row["final_time"])]}}
                        replay = directory / "last_layer"
                        recovered = numerical(cli, replay, replay_problem, scheme, n, cfl)
                        if recovered["status"] == "complete":
                            case = read_case(replay)
                            ax.plot(case.x, case.values["density"][-1], ls=":",
                                    label=f"CFL={cfl:g}, t={case.times[-1]:.4g} до сбоя")
                        else:
                            ax.plot([], [], label=f"CFL={cfl:g}: сбой, слой недоступен")
                    else:
                        ax.plot([], [], label=f"CFL={cfl:g}: {row['status']}")
                ax.set(title=f"Торо {index} · N={n} · {SCHEME_NAMES[scheme]}", xlabel="x", ylabel="ρ")
                ax.legend(fontsize=8)
                ax.grid(alpha=.2)
                save_plot(fig, directory / "limit.png")
    save_table(output / "cfl_runs.csv", rows)
    save_table(output / "cfl_limits.csv", limits)
    for n in (200, 400, 800):
        for scheme in SCHEMES:
            table = {}
            for row in rows:
                if row["cells"] != n or row["scheme"] != scheme:
                    continue
                line = table.setdefault(row["test"], {"test": row["test"]})
                line[f'{row["cfl"]:g}'] = (
                    f'{float(row["epsilon_n"]):.6g} / {float(row["tv_plus"]):.6g} / {row["replacements"]}'
                    if row["status"] == "complete" else row["status"])
            save_table(output / f"cfl_{n}_{scheme}.csv", list(table.values()))


def local_errors(case, reference):
    # Густой эталон из C++ даёт оценку вклада локальных окон.
    # Полную epsilon_n для таблицы берём из квадратуры C++.
    n = len(case.x)
    mean = reference.values["density"][-1].reshape(n, -1).mean(axis=1)
    error = abs(case.values["density"][-1] - mean)
    covered = {"shock": case.x < case.x[0], "contact": case.x < case.x[0]}
    measured = set()
    for wave, _, band in smear(case, reference):
        if band:
            kind = "contact" if wave == "contact" else "shock"
            covered[kind] |= (band[0] <= case.x) & (case.x <= band[1])
            measured.add(kind)
    return {f"{kind}_epsilon": float(error[mask].sum()/n) if kind in measured else ""
            for kind, mask in covered.items()}


def part4(cli, problems, output):
    rows = []
    for index, problem in problems.items():
        folder = output / f"toro_{index}"
        print(f"Сходимость: Торо {index}", flush=True)
        reference = exact(cli, folder / "exact", problem, points=32*max(SIZES))
        fig, ax = plt.subplots(figsize=(8, 5))
        for scheme, style in zip(SCHEMES, STYLES):
            for cfl in ((.3, .45) if scheme == SCHEMES[1] else (.45, .9)):
                series = []
                for n in SIZES:
                    directory = folder / scheme / f"cfl_{cfl:g}" / str(n)
                    row = numerical(cli, directory, problem, scheme, n, cfl)
                    local = (local_errors(read_case(directory), reference)
                             if row["status"] == "complete" else {"shock_epsilon": "", "contact_epsilon": ""})
                    series.append({"test": index, **row, **local, "order_to_2n": ""})
                convergence_orders(series)
                errors = [float(row["epsilon_n"]) if row["status"] == "complete" else float("nan")
                          for row in series]
                ax.loglog(SIZES, errors, ls=style, marker=".", label=f"{SCHEME_NAMES[scheme]}, CFL={cfl:g}")
                rows.extend(series)
        first = next(float(row["epsilon_n"]) for row in rows if row["test"] == index and row["epsilon_n"])
        for power in (1, 2):
            ax.loglog(SIZES, [first*(SIZES[0]/n)**power for n in SIZES], ":", color=".4", label=f"наклон −{power}")
        ax.set(title=f"Сходимость на тесте Торо {index}", xlabel="N", ylabel="εN")
        ax.grid(alpha=.2)
        ax.legend(fontsize=8)
        save_plot(fig, folder / "convergence.png")
    save_table(output / "convergence.csv", rows)


def part42(cli, _problems, output):
    problem = tomllib.loads((ROOT / "configs" / "entropy_wave.toml").read_text())
    sizes = (25, 50, *SIZES)
    length = problem["domain"]["x"][1] - problem["domain"]["x"][0]
    rows = []
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True, layout="constrained")
    profile_fig, profile_axes = plt.subplots(1, 3, figsize=(13, 4), layout="constrained")
    for scheme, ax, profile in zip(SCHEMES, axes, profile_axes):
        print(f"Энтропийная волна: {SCHEME_NAMES[scheme]}", flush=True)
        for cfl in (.3, .5, .9):
            series = []
            for n in sizes:
                directory = output / scheme / f"cfl_{cfl:g}" / str(n)
                row = numerical(cli, directory, problem, scheme, n, cfl)
                row.update(order_to_2n="", max_abs_u_minus_1="", max_abs_p_minus_1="", mass_change="")
                if row["status"] == "complete":
                    case = read_case(directory)
                    values = case.values
                    # При t = 1 начальные средние служат эталоном по всему периоду.
                    error = values["density"][-1] - values["density"][0]
                    row.update(max_abs_u_minus_1=float(abs(values["velocity"] - 1).max()),
                               max_abs_p_minus_1=float(abs(values["pressure"] - 1).max()),
                               mass_change=float(length * error.mean()))
                    if n == 400 and cfl == .5:
                        profile.plot(case.x, error)
                series.append(row)
            convergence_orders(series)
            errors = [float(row["epsilon_n"]) if row["status"] == "complete" else float("nan")
                      for row in series]
            ax.loglog(sizes, errors, "o-", label=f"CFL={cfl:g}")
            rows.extend(series)
        ax.set(title=SCHEME_NAMES[scheme], xlabel="N")
        ax.grid(alpha=.2)
        profile.set(title=SCHEME_NAMES[scheme], xlabel="x")
        profile.grid(alpha=.2)
        for x in (.25, .75):
            profile.axvline(x, color=".6", ls=":")
    axes[0].set_ylabel("Ошибка плотности εN")
    axes[0].legend(fontsize=8)
    profile_axes[0].set_ylabel("ρчисл − ρ̄точн")
    profile_fig.suptitle("Локальная ошибка при N = 400, CFL = 0,5")
    save_table(output / "convergence.csv", rows)
    save_plot(fig, output / "convergence.png")
    save_plot(profile_fig, output / "local-error.png")


def part6(cli, problems, output):
    """Торо‑2. Контрольные опыты с пиком e в звёздной области."""
    problem = problems[2]
    t0, end = problem["domain"]["t"]
    controls = [(SCHEMES[0], 200, .45), (SCHEMES[1], 200, .45), (SCHEMES[2], 200, .45),
                (SCHEMES[2], 200, .3), (SCHEMES[2], 400, .45)]
    rows = []
    fig, axes = plt.subplots(3, 2, figsize=(10, 8), layout="constrained")
    time_fig, time_ax = plt.subplots(layout="constrained")
    fields = (*FIELDS, "entropy")
    for fraction in (1/6, 1/3, .5, 2/3, 1.):
        time = t0 + fraction*(end - t0)
        sample = {**problem, "domain": {**problem["domain"], "t": [t0, time]}}
        folder = output / f"t_{time:g}"
        reference = exact(cli, folder / "exact", sample)
        meta = reference.meta
        x0 = float(meta["x0"])
        lo = x0 + (time - t0)*float(meta["left_tail"])
        hi = x0 + (time - t0)*float(meta["right_tail"])
        rho, p, gamma = (float(meta[k]) for k in ("rho_star_left", "p_star", "gamma"))
        star = (rho, float(meta["u_star"]), p, p/((gamma - 1)*rho), p/rho**gamma)
        for scheme, n, cfl in controls:
            directory = folder / scheme / f"{n}_{cfl:g}"
            row = numerical(cli, directory, sample, scheme, n, cfl)
            row["time"] = time
            row.update(dict.fromkeys(fields, ""))
            row.update({"x_peak_e": "", "cells_above_10pct_e": "", "e_exact": star[3],
                        "e_at_exact_entropy": ""})
            if row["status"] == "complete":
                case = read_case(directory)
                # Смотрим отклонения внутри точной звёздной области между хвостами ВР.
                mask = (lo < case.x) & (case.x < hi)
                if mask.any():
                    for field, value in zip(fields, star):
                        row[field] = float(max(abs(case.values[field][-1][mask] - value)))
                    e = case.values["internal_energy"][-1][mask]
                    peak = e.argmax()
                    rho_peak = case.values["density"][-1][mask][peak]
                    row["internal_energy"] = float(max(e) - star[3])
                    row["x_peak_e"] = float(case.x[mask][peak])
                    row["cells_above_10pct_e"] = int((e > 1.1*star[3]).sum())
                    row["e_at_exact_entropy"] = float(star[4]*rho_peak**(gamma - 1)/(gamma - 1))
                if fraction == 1.:
                    label = f"{SCHEME_NAMES[scheme]} · N={n} · CFL={cfl:g}"
                    for ax, field in zip(axes.flat, fields):
                        ax.plot(case.x, case.values[field][-1], label=label)
            rows.append(row)
        if fraction == 1.:
            for ax, field in zip(axes.flat, fields):
                values = (reference.values["pressure"][-1]/reference.values["density"][-1]**gamma
                          if field == "entropy" else reference.values[field][-1])
                ax.plot(reference.x, values, color="black", ls=":", label="Точное")
                ax.set(title=LABELS[field], xlim=(x0-.1, x0+.1), xlabel="x")
                ax.grid(alpha=.2)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    axes[-1, -1].axis("off")
    axes[-1, -1].legend(handles, labels, loc="center", fontsize=8)
    fig.suptitle("Торо 2 · окрестность начального разрыва и контрольные опыты")
    save_plot(fig, output / "toro_2_controls.png")
    for scheme, n, cfl in controls:
        series = [row for row in rows if (row["scheme"], row["cells"], row["cfl"]) == (scheme, n, cfl)
                  and row["internal_energy"] != ""]
        time_ax.plot([row["time"] for row in series], [row["internal_energy"] for row in series],
                     marker=".", label=f"{SCHEME_NAMES[scheme]} · {n} · {cfl:g}")
    time_ax.set(xlabel="t", ylabel="max e − e*", title="Торо 2 · пик e внутри звёздной области")
    time_ax.legend(fontsize=8)
    time_ax.grid(alpha=.2)
    save_plot(time_fig, output / "toro_2_peak.png")
    save_table(output / "toro_2_controls.csv", rows)
    strength = []
    initials = problem["initials"]
    for speed in (2., 1., .5):
        state = {**initials, "left": {**initials["left"], "velocity": -speed},
                 "right": {**initials["right"], "velocity": speed}}
        sample = {**problem, "initials": state}
        folder = output / f"speed_{speed:g}"
        reference = exact(cli, folder / "exact", sample)
        directory = folder / "grid"
        result = numerical(cli, directory, sample, SCHEMES[2], 200, .45)
        case = read_case(directory)
        x0 = state["discontinuity"]
        center = abs(case.x - x0) <= 2*(case.x[1] - case.x[0])
        peak = float(max(case.values["internal_energy"][-1][center]))
        meta = reference.meta
        e_star = float(meta["p_star"])/((float(meta["gamma"]) - 1)*float(meta["rho_star_left"]))
        strength.append({"speed": speed, "peak_e": peak, "e_exact": e_star,
                         "peak_ratio": peak/e_star, **result})
    save_table(output / "toro_2_strength.csv", strength)


def main():
    """Запускает выбранные серии расчётов и сохраняет таблицы и графики."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("series", choices=("part2", "part3", "part4", "part4.2", "part6", "all"),
                        default="part2", nargs="?")
    parser.add_argument("--build", type=Path, default=ROOT / "build")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    cli = (args.build / "solver-cli").resolve()
    if not cli.is_file():
        parser.error(f"Сначала соберите {cli}")
    output = args.output or ROOT / "results" / ("toro-comparison" if args.series == "part2" else args.series)
    output.mkdir(parents=True, exist_ok=False)
    problems = {i: tomllib.loads((ROOT / "configs" / f"toro_{i}.toml").read_text()) for i in TESTS}
    series = {"part2": part2, "part3": part3, "part4": part4, "part4.2": part42, "part6": part6}
    if args.series != "all":
        series[args.series](cli, problems, output)
    else:
        for name, execute in series.items():
            directory = output / name
            directory.mkdir()
            execute(cli, problems, directory)


if __name__ == "__main__":
    main()
