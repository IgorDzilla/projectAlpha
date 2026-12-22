"""Постобработка зачётных серий без запуска solver-cli."""
import argparse
import math
import os
import shutil
import tempfile
from pathlib import Path

import zachet_table as z

os.environ.setdefault("MPLCONFIGDIR", str(z.ROOT / "build/matplotlib"))
from plot_toro_comparison import LABELS, plt, read_case, save_table, smear
import plot_transport

COLORS = dict(zip(z.CATALOG, ("#006DAC", "#C45512", "#00836B", "#7B4397",
                              "#B53250", "#826800", "#405270"), strict=True))
STYLES = dict(zip(z.CATALOG, ("-", "--", "-.", ":", (0, (5, 1, 1, 1)),
                              (0, (3, 1)), (0, (7, 2))), strict=True))
TITLES = {"sod": "Задача Сода", "smooth": "Гладкая волна",
          **{f"toro{i}": f"Торо {i}" for i in range(1, 6)}}


def save(fig, path):
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def profiles(out, test, n, cases, reference):
    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(9, 7))
    fig.suptitle(f"{TITLES[test]}   ·   N = {n}   ·   t = {reference.times[-1]:g}",
                 y=.99, weight="bold")
    for ax, field in zip(axes, ("density", "velocity", "pressure")):
        ax.plot(reference.x, reference.values[field][-1], color="#202737",
                lw=2.2, label="Точное решение")
        for scheme in z.METHODS:
            case = cases[scheme, test, n]
            ax.plot(case.x, case.values[field][-1], ls=STYLES[scheme], color=COLORS[scheme],
                    lw=1.5, label=z.CATALOG[scheme].label)
        ax.set_ylabel(LABELS[field])
        ax.set_xlim(0, 1)
        ax.grid(alpha=.2)
    axes[-1].set_xlabel("Координата x")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center",
               bbox_to_anchor=(.5, .953), ncol=4, frameon=False)
    fig.subplots_adjust(top=.82 if len(z.METHODS) > 3 else .88, hspace=.12)
    save(fig, out / f"profiles_{test}_{n}.png")


def comparison(out, rows, test, time_axis):
    fig, ax = plt.subplots(figsize=(8, 5))
    orders = []
    for index, scheme in enumerate(z.METHODS):
        marker = "os^DvPX"[index % 7]
        points = [rows[scheme, test, n] for n in z.SIZES[test]]
        sizes = [r["N"] for r in points]
        errors = [r["L1"] for r in points]
        times = [float(r["cpu_s"]) for r in points]
        if min(errors) <= 0:
            raise ValueError(f"{scheme} {test}: для логарифма требуется L1 > 0")
        p = [math.log(a/b) / math.log(m/n) for a, b, n, m in
             zip(errors, errors[1:], sizes, sizes[1:])]
        mean = sum(p) / len(p)
        orders.append(dict(test=test, scheme=scheme, mean_order=mean, last_order=p[-1]))
        label = z.CATALOG[scheme].label
        if not time_axis:
            label += f"   p = {p[-1]:.2f}" if test == "smooth" else f"   средний p = {mean:.2f}"
        ax.loglog(times if time_axis else sizes, errors, marker=marker,
                  color=COLORS[scheme], label=label, lw=2, ms=6)
    if not time_axis:
        ax.set_xticks(z.SIZES[test], labels=z.SIZES[test])
        ax.tick_params(axis="x", which="minor", labelbottom=False)
    ax.set_xlabel("Время интегрирования, с" if time_axis else "Число ячеек N")
    ax.set_ylabel("Ошибка плотности L₁")
    title = "Погрешность и время" if time_axis else "Сходимость"
    ax.set_title(f"{title}   ·   {TITLES[test]}", weight="bold", pad=12)
    ax.legend(frameon=False)
    ax.grid(which="both", alpha=.2)
    prefix = "work_precision" if time_axis else "convergence"
    save(fig, out / f"{prefix}_{test}.png")
    return orders


def compare_fluxes(out, fresh):
    data = {(r["flux"], r["test"]): r for r in fresh
            if r["scheme"] == "godunov" and r["N"] == 100 and r["test"] in z.RIEMANN}
    save_table(out / "riemann.csv", list(data.values()))
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    width = .8 / len(z.FLUXES)
    for ax, field, label in zip(axes, ("L1", "cpu_s"), ("Ошибка плотности L₁", "Время, мс")):
        for i, flux in enumerate(z.FLUXES):
            points = []
            for j, test in enumerate(z.RIEMANN):
                x = j + (i - (len(z.FLUXES)-1)/2) * width
                if (flux, test) in data:
                    value = float(data[flux, test][field])
                    points.append((x, value * (1000 if field == "cpu_s" else 1)))
                else:
                    ax.text(x, .05, "отказ", transform=ax.get_xaxis_transform(),
                            ha="center", color="#a13920", fontsize=9)
            ax.bar([x for x, _ in points], [v for _, v in points], width*.92, label=flux)
        ax.set_ylabel(label)
        ax.set_yscale("log")
        ax.grid(axis="y", alpha=.2)
        ax.set_axisbelow(True)
    axes[0].legend(frameon=False, ncol=len(z.FLUXES))
    axes[-1].set_xticks(range(len(z.RIEMANN)), [TITLES[t] for t in z.RIEMANN])
    fig.suptitle(f"Годунов   ·   N = 100   ·   CFL = {z.CATALOG['godunov'].cfl:g}", weight="bold")
    fig.tight_layout()
    save(fig, out / "riemann.png")


def render(out, fresh):
    compare_fluxes(out, fresh)
    fresh = [r for r in fresh if r["flux"] == z.CATALOG[r["scheme"]].flux]
    rows = {(r["scheme"], r["test"], r["N"]): r for r in fresh}
    cases = {}
    for scheme, test, n in rows:
        cases[scheme, test, n] = read_case(z.RAW / scheme / test / str(n))
    widths = []
    for test in z.RIEMANN:
        path = z.RAW / "exact" / test
        if path.with_suffix(".toml").read_text() != z.config_text(z.problem(test), z.REFERENCE_POINTS):
            raise ValueError(f"{test}: параметры эталона изменились. Повторите make run")
        reference = read_case(path)
        if not reference.direct_exact or reference.times[-1] != z.end_time(test):
            raise ValueError(f"{test}: неверный эталон")
        for n in ((200,) if test == "sod" else z.SIZES[test]):
            profiles(out, test, n, cases, reference)
        if test == "sod":
            for scheme in z.METHODS:
                for name, position, band in smear(cases[scheme, test, 200], reference):
                    if band is None:
                        raise ValueError(f"{scheme}: не удалось измерить ширину {name} на Соде")
                    width = band[1] - band[0]
                    widths.append(dict(scheme=scheme, wave=name, x=position, width=width,
                                       cells=width * 200))
    save_table(out / "sod_widths.csv", widths)
    orders = []
    for test in ("smooth", "sod"):
        orders.extend(comparison(out, rows, test, False))
        comparison(out, rows, test, True)
    save_table(out / "orders.csv", orders)
    save_table(out / "coverage.csv", list(z.coverage(rows)))


def main(transport_only=False):
    results = z.TABLE.parent
    if not z.RAW.is_dir():
        raise SystemExit("Нет исходных расчётов. Выполните make run")
    # Проверяем весь комплект до замены прошлой таблицы и рисунков.
    with tempfile.TemporaryDirectory(dir=results) as tmp:
        stage = Path(tmp)
        table = stage / "table.csv"
        if z.TABLE.exists():
            shutil.copyfile(z.TABLE, table)
        raw = z.RAW / "linear"
        failures = []
        fresh = list(z.linear.collect(raw) if transport_only else z.collect(stage / "cross", failures))
        z.update(table, fresh, failures)
        rows = z.read_table(table)
        if transport_only:
            z.linear.check(rows)
        else:
            z.check_current(rows, failures)
            (stage / "compare").mkdir()
            z.write_failures(stage / "compare", failures)
            shutil.copyfile(z.RAW / "machine.txt", stage / "compare/machine.txt")
            render(stage / "compare", [r for r in fresh if r["scheme"] in z.METHODS])
        (stage / "linear").mkdir()
        plot_transport.render(stage / "linear", raw, fresh)
        count = 0
        for out in stage.iterdir():
            if out.is_dir():
                target = results / out.name
                target.mkdir(exist_ok=True)
                count += len(list(out.glob("*.png")))
                for file in out.iterdir():
                    file.replace(target / file.name)
        table.replace(z.TABLE)
        if not transport_only:
            (results / "compare/riemann_machine.txt").unlink(missing_ok=True)
        print(f"Обновлено строк: {len(fresh)}. Рисунков: {count}. Каталог: {results}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--transport-only", action="store_true")
    args = parser.parse_args()
    main(args.transport_only)
    if not args.transport_only:
        import hw_series as hw
        hw.collect_gas(hw.REPORTS)
        hw.plot(hw.REPORTS, hw.read_rows(z.TABLE))
        hw.status()
