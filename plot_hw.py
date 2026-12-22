"""Рисунки четырёх домашних заданий из сохранённых результатов."""
import csv

import check_zachet as rules
import zachet_table as z
from hw_plan import COST, END, HW, TORO, case_folder, gas, hw_folder

SEMENOV = {"lin_godunov": "Годунов, s = 0", "lin_minmod": "minmod", "semenov_s0": "Семёнов от нуля",
           "semenov_mm": "Семёнов от minmod", "semenov_sim": "Семёнов, одновременный",
           "lin_vanleer": "ван Лир", "semenov_vl": "Семёнов от ван Лира"}


def series(rows, scheme, test):
    """Кривая основной серии: поток и CFL как в разделе 6, без вспомогательных вариантов."""
    flux = z.CATALOG[scheme].flux
    points = {}
    for row in rows:
        n = int(rules.number(row.get("n")))
        if (row.get("scheme"), row.get("flux"), row.get("test")) == (scheme, flux, test) \
                and abs(rules.number(row.get("cfl")) - z.case_cfl(scheme, test, n)) < 1e-12:
            points[n] = (float(row["cpu_s"]), float(row["l1"]))
    return [points[n] for n in sorted(points)]


def cost(hw, rows, path):
    """Строит cost.png, когда у всех сравниваемых схем есть данные. Иначе возвращает недостающие."""
    from process_results import COLORS, STYLES, TITLES, plt, save
    schemes, tests = COST[hw]
    missing = [f"{s} {t}" for t in tests for s in schemes if len(series(rows, s, t)) < 2]
    if missing:
        return missing
    cols = min(3, len(tests))
    fig, axes = plt.subplots((len(tests)+cols-1)//cols, cols, figsize=(4.6*cols, 3.8*((len(tests)+cols-1)//cols)),
                             squeeze=False, layout="constrained")
    for ax, test in zip(axes.flat, tests):
        for scheme in schemes:
            times, errors = zip(*series(rows, scheme, test))
            ax.loglog(times, errors, marker="o", ls=STYLES[scheme], color=COLORS[scheme],
                      label=z.CATALOG[scheme].label)
        ax.set(title=TITLES[test], xlabel="Время интегрирования, с", ylabel="Ошибка плотности L₁")
        ax.grid(which="both", alpha=.2)
    for ax in list(axes.flat)[len(tests):]:
        ax.remove()
    axes[0, 0].legend(frameon=False)
    path.parent.mkdir(parents=True, exist_ok=True)
    save(fig, path)
    return []


def gas_case(scheme, test, n, *, options=(), cfl=None):
    """Каталог газового расчёта: основная серия раздела 6 или вариант ДЗ с ключами [solver]."""
    base = scheme.removesuffix("_k0")
    if not options and scheme == base:
        return z.gas_folder(scheme, test, n, z.CATALOG[scheme].flux)
    hw = base
    return hw_folder(gas(hw, scheme, test, n, options=options, cfl=cfl))


def profiles(path, test, curves, title):
    """Плотность, скорость и давление нескольких расчётов с точным решением."""
    from plot_toro import read_case
    from process_results import LABELS, plt, save
    reference = read_case(z.RAW / "exact" / test)
    cases = [(label, read_case(folder)) for label, folder in curves]
    strip = len(cases) == 1 and cases[0][1].meta["scheme"] in ("eno3", "weno5")
    heights = [3, 1, 3, 3] if strip else [3, 3, 3]
    fig, axes = plt.subplots(len(heights), 1, height_ratios=heights, sharex=True,
                             figsize=(8.5, 7.5), layout="constrained")
    if strip:
        import numpy as np
        case = cases[0][1]
        weights = np.fromstring(case.meta["contact_weights"], sep=" ").reshape(-1, 3)
        if len(weights) != len(case.x)+1 or not np.allclose(weights.sum(axis=1), 1):
            raise ValueError(f"{path}: неверные веса на гранях")
        eno = case.meta["scheme"] == "eno3"
        names = ("S₀", "S₁", "S₂") if eno else ("ω₀", "ω₁", "ω₂")
        axes[1].stackplot(np.linspace(0, 1, len(weights)), *weights.T, step="mid", labels=names,
                          colors=("#4C72B0", "#DD8452", "#55A868"))
        axes[1].legend(ncol=1, loc="center left", bbox_to_anchor=(1.01, .5), fontsize=8, frameon=False)
        axes[1].set(ylim=(0, 1), ylabel="Шаблон" if eno else "Веса")
        if eno:
            axes[1].set_yticks([])
        axes = [axes[0], axes[2], axes[3]]
    for ax, field in zip(axes, ("density", "velocity", "pressure")):
        ax.plot(reference.x, reference.values[field][-1], color="#202737", lw=2, label="Точное решение")
        for (label, case), style in zip(cases, ("o", "s", "^")):
            ax.plot(case.x, case.values[field][-1], marker=style, ms=2.6, lw=.9, label=label)
        ax.set_ylabel(LABELS[field])
        ax.grid(alpha=.2)
    axes[-1].set_xlabel("Координата x")
    axes[0].set_title(title)
    axes[0].legend(frameon=False, fontsize=8)
    save(fig, path)


def transport_figure(path):
    """Составной профиль после пяти периодов при N = 100 для семи вариантов §15б."""
    from process_results import plt, save
    variants = ("lin_godunov", "lin_minmod", "semenov_s0", "semenov_mm",
                "semenov_sim", "lin_vanleer", "semenov_vl")
    fig, ax = plt.subplots(figsize=(9, 4.8), layout="constrained")
    ax.set_prop_cycle(color=("#8C8C8C", "#4C72B0", "#DD8452", "#C44E52", "#55A868", "#8172B3", "#937860"))
    for i, name in enumerate(variants):
        folder = case_folder("semenov", name, "composite", 100, .5, ())
        with (folder / "solution.csv").open() as f:
            rows = [r for r in csv.DictReader(f) if float(r["time"]) == END["adv_step"]]
        if i == 0:
            ax.plot([float(r["x"]) for r in rows], [float(r["u_exact"]) for r in rows],
                    color="#202737", lw=2, label="Точное решение")
        ax.plot([float(r["x"]) for r in rows], [float(r["u"]) for r in rows], lw=1, label=SEMENOV[name])
    ax.set(xlabel="Координата x", ylabel="u", title="Перенос, N = 100, C = 0,5, t = 5")
    ax.grid(alpha=.2)
    ax.legend(frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1.01, .5))
    save(fig, path)


def passes_figure(path):
    """Число проходов предельной реконструкции и время шага относительно minmod, N = 400."""
    from process_results import plt, save
    variants = ("lin_minmod", "semenov_s0", "semenov_mm", "semenov_sim", "lin_vanleer", "semenov_vl")
    passes, cost_ratio = [], []
    base = None
    for name in variants:
        meta = dict(line.split("=", 1) for line in
                    (case_folder("semenov", name, "composite", 400, .5, ()) / "run.txt").read_text().splitlines())
        step = float(meta["integration_seconds"]) / int(meta["accepted_steps"])
        base = base or step
        passes.append(float(meta.get("limit_passes_mean", 0)))
        cost_ratio.append(step / base)
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    labels = [SEMENOV[v] for v in variants]
    a.bar(labels, passes, color="#4C72B0")
    a.set(ylabel="Проходов за шаг (среднее)", title="Число проходов")
    b.bar(labels, cost_ratio, color="#DD8452")
    b.axhline(1, color="#202737", lw=.8)
    b.set(ylabel="Время шага / minmod", title="Стоимость шага, N = 400")
    for ax in (a, b):
        ax.tick_params(axis="x", rotation=30, labelsize=8)
        plt.setp(ax.get_xticklabels(), ha="right")
        ax.grid(axis="y", alpha=.2)
    save(fig, path)


def figures(names):
    from process_results import TITLES
    """Рисунки results/hw/*/*.png, на которые ссылаются \\plot в hw/*.tex."""
    for hw, n in (("eno3", 100), ("weno5", 100), ("maccormack", 200)):
        if hw not in names:
            continue
        label = z.CATALOG[hw].label
        for test in TORO:
            profiles(HW / hw / f"{test}.png", test, [(label, gas_case(hw, test, n))],
                     f"{label}, {TITLES[test]}, N = {n}, C = {z.case_cfl(hw, test, n):g}".replace(".", ","))
    if "eno3" in names:
        eno_comparison()
    if "maccormack" in names:
        profiles(HW / "maccormack/sod.png", "sod",
                 [("κ = 0", gas_case("maccormack_k0", "sod", 200, options=(("kappa", 0),))),
                  ("κ = 1", gas_case("maccormack", "sod", 200))], "Мак-Кормак, Сод, N = 200, C = 0,8")
    if "semenov" in names:
        transport_figure(HW / "semenov/transport.png")
        passes_figure(HW / "semenov/passes.png")


def eno_comparison():
    from process_results import TITLES
    profiles(HW / "eno3/sod.png", "sod", [("ENO-3", gas_case("eno3", "sod", 200)),
                                          ("ГКР", gas_case("gkr", "sod", 200))], "Сод, N = 200")
    from process_results import plt, save
    from plot_toro import read_case
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
    conservative = (("reconstruction_variables", "conservative"),)
    for ax, test in zip(axes, ("toro3", "toro4")):
        reference = read_case(z.RAW / "exact" / test)
        ax.plot(reference.x, reference.values["density"][-1], color="#202737", lw=2, label="Точное решение")
        for label, folder in (("характеристические", gas_case("eno3", test, 100)),
                              ("консервативные", gas_case("eno3", test, 100, options=conservative))):
            case = read_case(folder)
            ax.plot(case.x, case.values["density"][-1], marker=".", lw=.9, label=label + " переменные")
        ax.set(title=f"ENO-3, {TITLES[test]}, N = 100", xlabel="Координата x", ylabel="Плотность ρ")
        ax.grid(alpha=.2)
    axes[0].legend(frameon=False, fontsize=8)
    save(fig, HW / "eno3/variables.png")


def plot(names, rows):
    figures(names)
    if "maccormack" in names:
        from hw_maccormack import plot_diagnostics
        plot_diagnostics(rows, z.RAW / "diagnostics/alt/history.csv")
    for hw in names:
        missing = cost(hw, rows, HW / hw / "cost.png")
        print(f"{hw}/cost.png: " + ("готов" if not missing else "нет данных — " + ", ".join(missing)))
