import argparse
import csv
import hashlib
import json
import os
import re
import statistics
import subprocess
from pathlib import Path

import numpy as np

from benchmark_part5 import read_problem
from plot_toro_comparison import config_text, plt
from study_part6 import analyze_case, exact_case, load_profile, metadata, save_table, window_metrics


ROOT = Path(__file__).resolve().parent
MODES = ("primitive", "conservative", "characteristic")
LABELS = dict(zip(MODES, ("Примитивные", "Консервативные", "Характеристические")))
SCHEMES = {"ГК": "godunov_kolgan", "ГКР": "godunov_kolgan_rodionov"}


def density_front_width(x, density, low, high, left_density, right_density, position):
    indices = np.flatnonzero((x >= low) & (x <= high))
    if len(indices) < 2 or right_density <= left_density:
        return ""
    crossings = []
    for fraction in (.1, .9):
        target = left_density + fraction * (right_density-left_density)
        locations = []
        for i, j in zip(indices[:-1], indices[1:]):
            if density[i] <= target < density[j]:
                locations.append(float(x[i]+(target-density[i])*(x[j]-x[i])/(density[j]-density[i])))
        if not locations:
            return ""
        crossings.append(min(locations, key=lambda value: abs(value-position)))
    return crossings[1]-crossings[0] if crossings[1] >= crossings[0] else ""


def run_case(cli, output, problem, scheme, cells, cfl, mode, scale=1, history=True, reuse=False, test=2):
    name = f"{test}_{scheme}_n{cells}_c{cfl:g}_{mode}_s{scale:g}"
    folder = output / "cases" / name
    path = output / "inputs" / f"{name}.toml"
    text = config_text(problem, cells, scheme, cfl)
    command = [str(cli), str(path), "--output-dir", str(folder),
               "--reconstruction", mode, "--slope-scale", str(scale)]
    if history:
        command.append("--history")
    if reuse:
        if path.read_text(encoding="utf-8") != text:
            raise RuntimeError(f"Changed input for {name}")
        result = subprocess.CompletedProcess(command, int((folder / "exit_code.txt").read_text()),
            (folder / "stdout.txt").read_text(encoding="utf-8"),
            (folder / "stderr.txt").read_text(encoding="utf-8"))
    else:
        path.write_text(text, encoding="utf-8")
        result = subprocess.run(command, capture_output=True, text=True)
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "stdout.txt").write_text(result.stdout, encoding="utf-8")
        (folder / "stderr.txt").write_text(result.stderr, encoding="utf-8")
        (folder / "exit_code.txt").write_text(str(result.returncode))
    entry = dict(name=name, test=test, scheme=scheme, cells=cells, cfl=cfl, scale=scale,
                 control="reconstruction", hypothesis="Effect of reconstruction variables on heating or plateau oscillations",
                 problem=problem)
    row = analyze_case(cli, output, entry, folder)
    row["reconstruction"] = mode
    row["last_saved_time"] = metadata(folder).get("final_time", "")
    if result.returncode:
        row["error"] = result.stderr.strip()
        for key in list(row):
            if key.startswith(("peak_", "left_star_", "right_star_", "left_fan_", "right_fan_")) or key == "exact_e":
                row["last_profile_"+key] = row.pop(key)
        return row, folder
    if "operation_counts_match=1" not in result.stdout:
        raise RuntimeError(f"Operation count mismatch in {name}")
    if metadata(folder)["reconstruction_variables"] != ("none" if scheme == "godunov" else mode):
        raise RuntimeError(f"Incorrect reconstruction metadata in {name}")
    x, times, values = load_profile(folder)
    reference = metadata(exact_case(cli, output, problem))
    x0 = problem["initials"]["discontinuity"]
    elapsed = times[-1] - problem["domain"]["t"][0]
    if test == 5:
        shock = x0 + elapsed * float(reference["left_head"])
        contact = x0 + elapsed * float(reference["contact"])
        right_shock = x0 + elapsed * float(reference["right_head"])
        lo, hi = shock+.02, min(shock+.12, contact-.02)
        row.update(osc_window_left=lo, osc_window_right=hi)
        target = {"density": float(reference["rho_star_left"]),
                  "velocity": float(reference["u_star"]), "pressure": float(reference["p_star"])}
        mask = (x > lo) & (x < hi)
        row.update(window_metrics(x, values, mask, target, "osc_", fields=tuple(target)))
        density = values["density"][-1]
        dx = (problem["domain"]["x"][1]-problem["domain"]["x"][0])/len(x)
        row["contact_width"] = density_front_width(x, density, .5*(shock+contact),
            .5*(contact+right_shock), float(reference["rho_star_left"]),
            float(reference["rho_star_right"]), contact)
        row["slow_shock_width"] = density_front_width(x, density, problem["domain"]["x"][0],
            .5*(shock+contact), problem["initials"]["left"]["density"],
            float(reference["rho_star_left"]), shock)
        for name in ("contact_width", "slow_shock_width"):
            row[name+"_cells"] = row[name]/dx if row[name] != "" else ""
        if history:
            trace = np.genfromtxt(folder/"history.csv", delimiter=",", names=True)
            valid = (trace["shock_cells"] >= 3) & np.isfinite(trace["shock_pressure_amplitude"])
            late = valid & (trace["time"] >= problem["domain"]["t"][0] + .5*elapsed)
            row["history_pressure_max"] = float(np.max(trace["shock_pressure_amplitude"][valid])) if valid.any() else ""
            row["history_pressure_late_max"] = float(np.max(trace["shock_pressure_amplitude"][late])) if late.any() else ""
            if late.sum() >= 2:
                t = trace["time"][late]
                y = trace["shock_pressure_amplitude"][late]
                row["history_pressure_late_time_average"] = float(np.sum(.5*(y[1:]+y[:-1])*np.diff(t))/(t[-1]-t[0]))
        return row, folder
    if test == 3:
        tail = x0 + elapsed * float(reference["left_tail"])
        contact = x0 + elapsed * float(reference["contact"])
        width = contact - tail
        lo, hi = tail + .3 * width, contact - .1 * width
        row.update(osc_window_left=lo, osc_window_right=hi)
        mask = (x > lo) & (x < hi)
        target = {"density": float(reference["rho_star_left"]),
                  "velocity": float(reference["u_star"]), "pressure": float(reference["p_star"])}
        row.update(window_metrics(x, values, mask, target, "osc_", fields=tuple(target)))
        dx = (problem["domain"]["x"][1] - problem["domain"]["x"][0]) / len(x)
        plateau = (x > tail + 4*dx) & (x < contact - 4*dx)
        if plateau.any():
            row["velocity_overshoot"] = max(0, float(np.max(values["velocity"][-1][plateau]-target["velocity"])))
            row["pressure_undershoot"] = max(0, float(np.max(target["pressure"]-values["pressure"][-1][plateau])))
        return row, folder
    star = ((x >= x0 + elapsed * float(reference["left_tail"])) &
            (x <= x0 + elapsed * float(reference["right_tail"])))
    row["max_star_entropy"] = float(values["entropy"][-1][star].max())
    row["min_star_entropy"] = float(values["entropy"][-1][star].min())
    return row, folder


def measure_time(cli, output, row):
    path = output / "inputs" / f"{row['name']}.toml"
    times = []
    for repeat in range(4):
        command = [str(cli), str(path), "--reconstruction", row["reconstruction"],
                   "--slope-scale", str(row["scale"])]
        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode:
            raise RuntimeError(result.stderr)
        if repeat:
            times.append(float(re.search(r"integration_seconds=([^\r\n]+)", result.stdout)[1]))
    row.update(median_seconds=statistics.median(times), min_seconds=min(times), max_seconds=max(times))


def profile_difference(first, second):
    x1, t1, v1 = load_profile(first)
    x2, t2, v2 = load_profile(second)
    if not np.array_equal(x1, x2) or t1[-1] != t2[-1]:
        raise RuntimeError("Compared profiles have different grids or final times")
    return max(float(np.max(abs(v1[field][-1]-v2[field][-1]) /
                    np.maximum(1, abs(v2[field][-1])))) for field in v1)


def plot_results(output, rows, folders, reference, cells, cfl, test=2):
    if test == 3:
        plot_toro3(output, rows, folders, reference, cells, cfl)
        return
    if test == 5:
        plot_toro5(output, rows, folders, reference, cells, cfl)
        return
    xref, _, vref = load_profile(reference)
    for n in cells:
        fig, axes = plt.subplots(2, 2, figsize=(11, 6), sharex=True)
        for i, (label, scheme) in enumerate(SCHEMES.items()):
            for j, field in enumerate(("internal_energy", "entropy")):
                ax = axes[i, j]
                ax.plot(xref, vref[field][-1], "k--", linewidth=1.5, label="Точное")
                failures = []
                for k, mode in enumerate(MODES):
                    row = next(r for r in rows if r["scheme"] == scheme and
                               r["cells"] == n and r["reconstruction"] == mode)
                    if row["status"] != "complete":
                        failures.append(f"{LABELS[mode]}: расчёт прерван")
                        continue
                    x, _, values = load_profile(folders[row["name"]])
                    ax.plot(x, values[field][-1], label=LABELS[mode], color=f"C{k}", linewidth=1.4)
                ax.set(title=f"{label}, {'внутренняя энергия e' if j == 0 else 's = p / ρᵞ'}",
                       xlim=(.4, .6), xlabel="x")
                ax.minorticks_off()
                ax.grid(alpha=.2)
                if j == 0:
                    ax.legend(fontsize=8, loc="upper left")
                    if failures:
                        ax.text(.02, .97, "\n".join(failures), transform=ax.transAxes,
                                va="top", fontsize=8, color="darkred")
                        ax.get_legend().set_bbox_to_anchor((0, .78))
        fig.suptitle(f"Торо-2, N={n}, CFL={cfl:g}, t=0.15")
        fig.tight_layout()
        fig.savefig(output / f"toro_2_reconstruction_n{n}.png", dpi=160)
        plt.close(fig)


def plot_toro3(output, rows, folders, reference, cells, cfl):
    meta = metadata(reference)
    elapsed = float(meta["t_end"])-float(meta["t_start"])
    tail = float(meta["x0"])+elapsed*float(meta["left_tail"])
    contact = float(meta["x0"])+elapsed*float(meta["contact"])
    windows = {"plateau": (tail+.02, contact-.02),
               "oscillations": (tail+.3*(contact-tail), contact-.1*(contact-tail))}
    for n in cells:
        for label, scheme in SCHEMES.items():
            for window, (lo, hi) in windows.items():
                if window == "plateau":
                    dx = (float(meta["x_max"])-float(meta["x_min"])) / n
                    lo, hi = tail+4*dx, contact-4*dx
                fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
                failures = []
                for k, mode in enumerate(MODES):
                    row = next(r for r in rows if r["scheme"] == scheme and
                               r["cells"] == n and r["reconstruction"] == mode)
                    if row["status"] != "complete":
                        failures.append(LABELS[mode]+": расчёт прерван")
                        continue
                    x, _, values = load_profile(folders[row["name"]])
                    mask = (x > lo) & (x < hi)
                    for ax, field, key in zip(axes, ("velocity", "pressure"), ("u_star", "p_star")):
                        ax.plot(x[mask], values[field][-1][mask]-float(meta[key]),
                                color=f"C{k}", label=LABELS[mode], linewidth=1.3)
                for ax, title in zip(axes, ("Скорость: u − u*", "Давление: p − p*")):
                    ax.axhline(0, color="black", linestyle="--", linewidth=1, label="Точное")
                    ax.set(title=title, xlabel="x", ylabel="Отклонение от точного плато", xlim=(lo, hi))
                    ax.grid(alpha=.2)
                    ax.minorticks_off()
                axes[0].legend(fontsize=8)
                if failures:
                    axes[1].text(.02, .97, "\n".join(failures), transform=axes[1].transAxes,
                                 va="top", fontsize=8, color="darkred")
                suffix = "плато после разрежения" if window == "plateau" else "увеличенный участок колебаний"
                fig.suptitle(f"Торо-3, {label}, N={n}, CFL={cfl:g}, θ={row['scale']:g}: {suffix}")
                short = "GK" if scheme == "godunov_kolgan" else "GKR"
                fig.savefig(output / f"toro_3_{short}_{window}_n{n}.png", dpi=170)
                plt.close(fig)


def plot_toro5(output, rows, folders, reference, cells, cfl):
    meta = metadata(reference)
    xref, _, vref = load_profile(reference)
    for n in cells:
        for label, scheme in SCHEMES.items():
            selected = [next(r for r in rows if r["scheme"] == scheme and
                             r["cells"] == n and r["reconstruction"] == mode) for mode in MODES]
            short = "GK" if scheme == "godunov_kolgan" else "GKR"
            for kind in ("oscillations", "plateau", "profiles", "history"):
                if kind == "history":
                    fig, ax = plt.subplots(figsize=(8, 4), layout="constrained")
                    axes = [ax]
                else:
                    fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
                failures = []
                for k, row in enumerate(selected):
                    mode = row["reconstruction"]
                    if row["status"] != "complete":
                        failures.append(LABELS[mode]+": расчёт прерван")
                        continue
                    folder = folders[row["name"]]
                    if kind == "history":
                        h = np.genfromtxt(folder/"history.csv", delimiter=",", names=True)
                        mask = (h["shock_cells"] >= 3) & np.isfinite(h["shock_pressure_amplitude"])
                        axes[0].plot(h["time"][mask], h["shock_pressure_amplitude"][mask],
                                     color=f"C{k}", label=LABELS[mode], linewidth=1.2)
                        continue
                    x, _, values = load_profile(folder)
                    if kind == "oscillations":
                        lo, hi = row["osc_window_left"], row["osc_window_right"]
                        mask = (x > lo) & (x < hi)
                    elif kind == "plateau":
                        elapsed = float(meta["t_end"])-float(meta["t_start"])
                        dx = (float(meta["x_max"])-float(meta["x_min"]))/n
                        lo = float(meta["x0"])+elapsed*float(meta["left_head"])+4*dx
                        hi = float(meta["x0"])+elapsed*float(meta["contact"])-4*dx
                        mask = (x > lo) & (x < hi)
                    else:
                        mask = np.ones(len(x), dtype=bool)
                    fields = ("velocity", "pressure") if kind == "plateau" else ("density", "pressure")
                    keys = ("u_star", "p_star") if kind == "plateau" else ("rho_star_left", "p_star")
                    for ax, field, key in zip(axes, fields, keys):
                        y = values[field][-1][mask]
                        if kind in ("oscillations", "plateau"):
                            y = y-float(meta[key])
                        ax.plot(x[mask], y, color=f"C{k}", label=LABELS[mode], linewidth=1.3)
                if kind == "history":
                    axes[0].set(xlabel="t", ylabel="Максимум |p − p*| за ударом")
                else:
                    fields = ("velocity", "pressure") if kind == "plateau" else ("density", "pressure")
                    titles = ("Скорость u", "Давление p") if kind == "plateau" else ("Плотность ρ", "Давление p")
                    for ax, field, title in zip(axes, fields, titles):
                        if kind in ("oscillations", "plateau"):
                            ax.axhline(0, color="black", linestyle="--", linewidth=1, label="Точное")
                            ax.set(ylabel="Отклонение от точного плато", xlabel="x", title=title)
                        else:
                            ax.plot(xref, vref[field][-1], "k--", linewidth=1, label="Точное")
                            ax.set(xlabel="x", title=title, xlim=(.5, .97))
                for ax in axes:
                    ax.minorticks_off()
                    ax.grid(alpha=.2)
                axes[0].legend(fontsize=8)
                if failures:
                    axes[-1].text(.02, .97, "\n".join(failures), transform=axes[-1].transAxes,
                                  va="top", fontsize=8, color="darkred")
                title = {"oscillations": "колебания за медленным ударом",
                         "plateau": "всё измеряемое плато за медленным ударом",
                         "profiles": "профили и размазывание контакта", "history": "история колебаний"}[kind]
                fig.suptitle(f"Торо-5, {label}, N={n}, CFL={cfl:g}, θ={selected[0]['scale']:g}: {title}")
                fig.savefig(output/f"toro_5_{short}_{kind}_n{n}.png", dpi=170)
                plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--build", type=Path, default=ROOT / "build-benchmark")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--test", type=int, choices=(2, 3, 5), default=2)
    parser.add_argument("--sizes", nargs="+", type=int, default=[200, 800])
    parser.add_argument("--cfl", type=float, default=.45)
    parser.add_argument("--slope-scale", type=float, default=1)
    parser.add_argument("--stage", choices=("run", "analyze"), default="run")
    args = parser.parse_args()
    if any(n < 10 or n % 2 for n in args.sizes) or not 0 < args.cfl <= 1 or not 0 <= args.slope_scale <= 1:
        parser.error("Use even cell counts >=10, CFL in (0,1] and slope scale in [0,1]")
    cli = (args.build / ("solver-cli.exe" if os.name == "nt" else "solver-cli")).resolve()
    default_folder = "part6-reconstruction" if args.test == 2 else f"part6-reconstruction-toro{args.test}"
    output = (args.output or ROOT / "results" / default_folder).resolve()
    reuse = args.stage == "analyze"
    previous = {}
    if reuse:
        manifest = json.loads((output / "manifest.json").read_text(encoding="utf-8"))
        if hashlib.sha256(cli.read_bytes()).hexdigest() != manifest["executable_sha256"]:
            raise RuntimeError("Executable changed since this experiment")
        args.sizes, args.cfl, problem = manifest["sizes"], manifest["cfl"], manifest["problem"]
        args.test, args.slope_scale = manifest.get("test", 2), manifest["slope_scale"]
        with (output / "measurements.csv").open(encoding="utf-8-sig", newline="") as stream:
            previous = {r["name"]: r for r in csv.DictReader(stream)}
    else:
        output.mkdir(parents=True, exist_ok=False)
        (output / "inputs").mkdir()
        problem = read_problem(f"toro_{args.test}.toml")
        manifest = dict(sizes=args.sizes, cfl=args.cfl, problem=problem,
                        executable=str(cli), executable_sha256=hashlib.sha256(cli.read_bytes()).hexdigest(),
                        modes=MODES, test=args.test, slope_scale=args.slope_scale, timed_repeats=3, warmup_runs=1,
                        oscillation_window=("slow shock + 0.02 to min(slow shock + 0.12, contact - 0.02)"
                                            if args.test == 5 else
                                            "left tail + 0.3*(contact-left tail) to contact - 0.1*(contact-left tail)"),
                        predictor="Original GKR predictor and primitive half-time averaging; slopes frozen at time n")
        (output / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    rows, folders, checks = [], {}, []
    for cells in args.sizes:
        for scheme in SCHEMES.values():
            for mode in MODES:
                row, folder = run_case(cli, output, problem, scheme, cells, args.cfl, mode,
                                       scale=args.slope_scale, reuse=reuse, test=args.test)
                if row["status"] == "complete":
                    if reuse:
                        for key in ("median_seconds", "min_seconds", "max_seconds"):
                            row[key] = float(previous[row["name"]][key])
                    else:
                        measure_time(cli, output, row)
                    history = np.genfromtxt(folder / "history.csv", delimiter=",", names=True)
                    if args.test == 2:
                        row["first_step_entropy"] = float(history["center_s"][1])
                    if len(history) != int(row["accepted_steps"]) + 1:
                        raise RuntimeError("Incomplete history")
                rows.append(row)
                folders[row["name"]] = folder
                save_table(output / "measurements.csv", rows)
                metric = "peak_e" if args.test == 2 else "osc_pressure_excess_tv"
                print(row["name"], row["status"], metric+"=", row.get(metric), flush=True)
                if mode == "primitive" and row["status"] == "complete" and args.cfl == .45 and args.slope_scale == 1:
                    short = "GK" if scheme == "godunov_kolgan" else "GKR"
                    control = "baseline" if cells == 200 else "refine"
                    old = ROOT / "results" / "part6" / "cases" / f"{args.test}_{short}_n{cells}_c0.45_s1_{control}"
                    if old.exists():
                        error = profile_difference(folder, old)
                        checks.append(dict(check="primitive_regression", scheme=scheme, cells=cells,
                                           max_scaled_difference=error))
                        if error > 3e-12:
                            raise RuntimeError("Default primitive reconstruction changed")
    cells = args.sizes[0]
    godunov, godunov_folder = run_case(cli, output, problem, "godunov", cells, args.cfl, "primitive",
                                     reuse=reuse, test=args.test)
    if godunov["status"] != "complete":
        raise RuntimeError("Godunov reference failed")
    for scheme in SCHEMES.values():
        for mode in MODES:
            row, folder = run_case(cli, output, problem, scheme, cells, args.cfl, mode,
                                   scale=0, history=False, reuse=reuse, test=args.test)
            if row["status"] != "complete":
                raise RuntimeError(f"Zero-slope control failed for {scheme}/{mode}")
            error = profile_difference(folder, godunov_folder)
            checks.append(dict(check="zero_slopes_equal_godunov", scheme=scheme, reconstruction=mode,
                               cells=cells, max_scaled_difference=error))
            if error > 3e-12:
                raise RuntimeError("Zero slopes do not reproduce Godunov")
    (output / "checks.json").write_text(json.dumps(checks, indent=2), encoding="utf-8")
    summary = []
    for row in rows:
        base = next(r for r in rows if r["scheme"] == row["scheme"] and
                    r["cells"] == row["cells"] and r["reconstruction"] == "primitive")
        keys = ("scheme", "cells", "cfl", "scale", "reconstruction", "status", "last_saved_time", "error",
                "peak_e", "exact_e", "peak_ratio", "peak_entropy", "max_star_entropy", "min_star_entropy",
                "epsilon_n", "tv_plus", "replacements",
                "first_step_entropy", "median_seconds", "min_seconds", "max_seconds")
        if args.test == 3:
            keys = ("scheme", "cells", "cfl", "scale", "reconstruction", "status", "last_saved_time", "error",
                    "left_star_velocity_amplitude", "left_star_pressure_amplitude", "velocity_overshoot",
                    "pressure_undershoot", "osc_window_left", "osc_window_right", "osc_cells",
                    "osc_velocity_amplitude", "osc_velocity_excess_tv", "osc_velocity_extrema",
                    "osc_pressure_amplitude", "osc_pressure_excess_tv", "osc_pressure_extrema",
                    "epsilon_n", "tv_plus", "replacements", "median_seconds", "min_seconds", "max_seconds")
        if args.test == 5:
            keys = ("scheme", "cells", "cfl", "scale", "reconstruction", "status", "last_saved_time", "error",
                    "left_star_pressure_amplitude", "left_star_density_amplitude",
                    "osc_window_left", "osc_window_right", "osc_cells", "osc_pressure_amplitude",
                    "osc_pressure_excess_tv", "osc_pressure_extrema", "osc_pressure_peak_spacing_cells",
                    "osc_density_amplitude", "osc_density_excess_tv", "osc_density_extrema",
                    "contact_width", "contact_width_cells", "slow_shock_width", "slow_shock_width_cells",
                    "history_pressure_max", "history_pressure_late_max", "history_pressure_late_time_average",
                    "epsilon_n", "tv_plus", "replacements", "median_seconds", "min_seconds", "max_seconds")
        brief = {key: row.get(key, "") for key in keys}
        if args.test == 2 and row["status"] == "complete" and base["status"] == "complete":
            brief["energy_excess_reduction_percent"] = 100 * (1-(row["peak_e"]-row["exact_e"])/
                                                             (base["peak_e"]-base["exact_e"]))
            brief["entropy_excess_reduction_percent"] = 100 * (1-(row["peak_entropy"]-.4)/
                                                              (base["peak_entropy"]-.4))
        if args.test == 3 and row["status"] == "complete" and base["status"] == "complete":
            brief["velocity_peak_reduction_percent"] = 100*(1-row["left_star_velocity_amplitude"]/
                                                            base["left_star_velocity_amplitude"])
            if base["osc_pressure_excess_tv"] > 1e-12:
                brief["pressure_oscillation_reduction_percent"] = 100*(1-row["osc_pressure_excess_tv"]/
                                                                       base["osc_pressure_excess_tv"])
        if args.test == 5 and row["status"] == "complete" and base["status"] == "complete":
            brief["pressure_amplitude_reduction_percent"] = 100*(1-row["osc_pressure_amplitude"]/
                                                                  base["osc_pressure_amplitude"])
            brief["density_error_change_percent"] = 100*(float(row["epsilon_n"])/float(base["epsilon_n"])-1)
        summary.append(brief)
    save_table(output / "summary.csv", summary)
    plot_results(output, rows, folders, exact_case(cli, output, problem), args.sizes, args.cfl, args.test)


if __name__ == "__main__":
    main()
