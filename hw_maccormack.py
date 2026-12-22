"""ДЗ 4. Диагностика стадий из solver-cli и таблицы сравнения из results/table.csv."""
import math
import subprocess
import tempfile
from pathlib import Path

import hw_series as hw
import plot_hw
from hw_plan import HW, gas
from process_results import plt, save, read_case, smear
from plot_toro_comparison import fronts

OUT = HW / "maccormack"
ROOT = hw.z.ROOT
TESTS = (("smooth", "Волна", 160), ("sod", "Сод", 200), ("toro3", "Торо 3", 100))


def interpolate(points, budget):
    """Интерполяция log E по log t только внутри измеренного диапазона."""
    for (a, ea), (b, eb) in zip(points, points[1:]):
        if a <= budget <= b and a < b:
            return ea * math.exp(math.log(eb / ea) * math.log(budget / a) / math.log(b / a))
    raise ValueError(f"Нет интервала для бюджета {budget}")


def number(x, digits):
    return f"{x:.{digits}f}".replace(".", ",")


def macro(name, rows):
    return "\\newcommand{\\" + name + "}{%\n" + "".join(
        " & ".join(map(str, row)) + r"\\" + "\n" for row in rows) + "}\n"


def comparison(rows):
    fixed, equal, differences = [], [], []
    for test, label, n in TESTS:
        curves = []
        for name, title in (("maccormack", "Мак-Кормак"), ("gkr", "ГКР")):
            curve = plot_hw.series(rows, name, test)
            if len(curve) < 2 or any(a[0] >= b[0] for a, b in zip(curve, curve[1:])):
                raise ValueError(f"{name} {test}: проверьте монотонность времени при сгущении сетки")
            curves.append(curve)
            row, = [r for r in rows if r["scheme"] == name and r["test"] == test
                    and int(r["n"]) == n and r["flux"] == hw.z.CATALOG[name].flux
                    and float(r["cfl"]) == hw.z.case_cfl(name, test, n)]
            sec, steps = float(row["cpu_s"]), int(row["steps"])
            fixed.append((label, title, n, number(float(row["l1"]), 6), steps,
                          number(sec*1000, 3), number(sec*1e6/steps, 1)))
        low, high = max(c[0][0] for c in curves), min(c[-1][0] for c in curves)
        if low > high:
            raise ValueError(f"{test}: диапазоны времени не пересекаются")
        t = math.sqrt(low*high)
        a, b = [interpolate(curve, t) for curve in curves]
        equal.append((label, number(t*1000, 3), number(a, 6), number(b, 6), number(a/b, 3)))
        delta = (a/b-1)*100
        direction = "больше" if delta > 0 else "меньше"
        differences.append(f"на {number(abs(delta), 1)}\\,\\% {direction}" if abs(delta) >= .05
                           else "практически такая же")
    wave, sod_diff, toro = differences
    summary = f"на гладкой волне {wave}, на Соде {sod_diff}, на Торо-3 {toro}"
    return (macro("fixedGrid", fixed) + macro("equalTime", equal)
            + "\\newcommand{\\costSummary}{" + summary + "}\n")


def machine_info():
    machine = hw.z.timing.read_machine(hw.z.TABLE.parent / "compare/machine.txt")
    cpu = machine["cpu"].replace("(R)", "").replace("(TM)", "")
    description = f'{cpu}, {machine["compiler"]}'.replace("_", r"\_")
    return "\\newcommand{\\machineInfo}{" + description + "}\n"


def diagnostic(folder, name, text, history=False):
    cfg = folder / (name + ".toml")
    cfg.write_text(text)
    dest = folder / name
    cmd = [ROOT / "build/solver-cli", cfg, "--output-dir", dest]
    subprocess.run(cmd + (["--history"] if history else []), check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    return read_case(dest)


def toro_limit(folder):
    """Локализовать границу на сетке CFL с шагом 10⁻⁶ по принятым слоям."""
    def completes(index):
        run = gas("maccormack", "maccormack", "toro2", 200, cfl=index / 1_000_000)
        try:
            case = diagnostic(folder, f"toro2_{index}", hw.gas_config(run), history=True)
        except subprocess.CalledProcessError as error:
            if "positive finite density/pressure" not in error.stderr or "p=-" not in error.stderr:
                raise RuntimeError(error.stderr) from error
            return False
        history = hw.read_rows(case.directory / "history.csv")
        if float(history[-1]["time"]) != run.t_end or min(float(r["min_pressure"]) for r in history) <= 0:
            raise ValueError(f"Торо-2, C={run.CFL}: проверьте историю расчёта")
        return True

    lo, hi = 200000, 210000
    if not completes(lo) or completes(hi):
        raise ValueError("Граница Торо-2 вне интервала [0.2, 0.21]")
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if completes(mid):
            lo = mid
        else:
            hi = mid
    print(f"Торо-2: C={lo/1e6} проходит, C={hi/1e6} даёт отрицательное давление")
    if (lo, hi) != (201723, 201724):
        raise ValueError("Граница Торо-2 изменилась. Обновите варианты в hw_plan.py и отчёт")


def sod(folder, rows):
    ref = diagnostic(folder, "exact", hw.z.config_text(hw.z.problem("sod"), 4000))
    contact = next(f for f in fronts(ref) if f[0] == "contact")
    center, left = contact[1:3]
    edges = fronts(ref, all_edges=True)
    lo = (center + max(x for x in edges if x < center))/2
    hi = (center + min(x for x in edges if x > center))/2
    widths = []
    for kappa in (0, .5, 1, 2):
        run = gas("maccormack", "maccormack_k0" if not kappa else "maccormack",
                  "sod", 200, options=(("kappa", kappa),))
        case = diagnostic(folder, f"k{kappa}", hw.gas_config(run))
        band = {wave: (pair[1]-pair[0])*run.N for wave, _, pair in smear(case, ref)}
        peak = max(case.values["density"][-1][(case.x >= lo) & (case.x <= hi)])
        widths.append((str(kappa).replace(".", ","), number(float(case.meta["epsilon_n"]), 6),
                       number((peak/left-1)*100, 2), number(band["right_shock"], 2),
                       number(band["contact"], 2)))

    plot_diagnostics(rows, pressure_history(folder))
    return macro("sodWidths", widths)


def pressure_history(folder):
    folder.mkdir(parents=True, exist_ok=True)
    alt = gas("maccormack", "maccormack_k0", "sod", 200,
              options=(("kappa", 0), ("alternate", True)))
    case = diagnostic(folder, "alt", hw.gas_config(alt), history=True)
    return case.directory / "history.csv"


def plot_diagnostics(rows, history):
    steps = hw.read_rows(history)[1:]
    pred = [float(r["min_predictor_pressure"]) for r in steps]
    corr = [float(r["min_pressure"]) for r in steps]
    first = next(i for i, p in enumerate(pred, 1) if p < 0)
    print(f"Сод, C=0.8, чередование: первое p*<0 на шаге {first}, "
          f"min p*={min(pred):.8g}, min p={min(corr):.8g}, min p(T)={corr[-1]:.8g}")
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 3.8), layout="constrained")
    for scheme, label, color in (("maccormack_k0", "κ = 0", "#b54323"),
                                  ("maccormack", "κ = 1", "#006e70")):
        points = sorted((int(r["n"]), float(r["l1"])) for r in rows
                        if r["test"] == "sod" and r["scheme"] == scheme)
        a.loglog(*zip(*points), "o-", color=color, label=label)
    a.set_xticks([50, 100, 200, 400, 800], labels=["50", "100", "200", "400", "800"])
    a.set(title="Без чередования", xlabel="Число ячеек", ylabel="Ошибка плотности L₁")
    b.axhline(0, color="#606875", lw=.9)
    for data, label, color in ((pred, "Предиктор", "#b54323"), (corr, "Корректор", "#006e70")):
        b.plot(range(1, 31), data[:30], ".-", color=color, label=label)
    b.set(title="Чередование, κ = 0, N = 200", xlabel="Номер шага", ylabel="Минимум давления")
    for ax in (a, b):
        ax.grid(alpha=.2)
        ax.legend(frameon=False, loc="best")
    save(fig, OUT / "diagnostics.png")


def entropy(folder, rows):
    """Скачок между двумя соседними ячейками у x=0,5 и ошибка по всей области."""
    values = []
    for n in hw.z.SIZES["sod"]:
        row = [n]
        for kappa in (0, 1):
            scheme = "maccormack" if kappa else "maccormack_k0"
            run = gas("maccormack", scheme, "sod", n, options=(("kappa", kappa),))
            case = diagnostic(folder, f"sod{n}_{kappa}", hw.gas_config(run))
            recorded, = [r for r in rows if hw.present([r], run)]
            err = float(case.meta["epsilon_n"])
            if not math.isclose(err, float(recorded["l1"]), rel_tol=1e-8):
                raise ValueError(f"{scheme}, N={n}: ошибка отличается от results/table.csv")
            left, right = case.values["density"][-1][n//2-1:n//2+1]
            row.extend((number(err, 6), number(abs(left-right), 5)))
        values.append(row)
    return macro("sodConvergence", values)


if __name__ == "__main__":
    table = hw.read_rows(hw.z.TABLE)
    content = machine_info() + comparison(table)
    with tempfile.TemporaryDirectory() as temp:
        toro_limit(Path(temp))
        content += sod(Path(temp), table) + entropy(Path(temp), table)
    plot_hw.cost("maccormack", table, OUT / "cost.png")
    (ROOT / "hw/maccormack-data.tex").write_text(content)
