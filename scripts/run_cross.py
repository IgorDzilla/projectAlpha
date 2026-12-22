"""Section 3. Run cross-cli, retain unsuccessful trials and compare energy forms."""
import argparse
import csv
import math
from pathlib import Path
import re
import subprocess
import tomllib
import time

import os
import sys

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import timing

ROOT = Path(__file__).resolve().parents[1]
CASES = {"sod": (0.2, 1.0, 0.125, 0.1), "toro3": (0.012, 1000.0, 1.0, 0.01)}
FORMS = ("internal", "total", "weighted")
VISCOSITY = {"q0": (0, 0), "q1": (0.3, 0), "q2": (0, 2), "q12": (0.3, 2)}
COLUMNS = "scheme flux test N CFL t_end L1 Linf cpu_s steps TV_growth".split()


def write_csv(path, rows, columns=None):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, columns or list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def config_text(case, form, mode, cfl):
    text = (ROOT / "configs/zachet/cross" / f"{case}.toml").read_text(encoding="utf-8")
    t, pl, rho, pr = CASES[case]
    base = tomllib.loads(text)
    if (base["problem"] != dict(t_end=t, gamma=1.4, boundary="pressure")
            or base["grid"] != dict(cells=200, x_min=0, x_max=1)
            or base["initials"] != dict(discontinuity=0.5,
                                        left=dict(density=1, velocity=0, pressure=pl),
                                        right=dict(density=rho, velocity=0, pressure=pr))):
        raise ValueError(f"{case}: input differs from section 3.4")
    nu1, nu2 = VISCOSITY[mode]
    for key, value in dict(energy_form=f'"{form}"', nu1=nu1, nu2=nu2, cfl=cfl,
                           directory='"."').items():
        text, count = re.subn(rf"^{key}\s*=.*$", f"{key} = {value}", text, flags=re.M)
        if count != 1:
            raise ValueError(f"Expected one {key} in {case}")
    return text


def run(cli, directory, case, form, mode, cfl):
    directory.mkdir(parents=True, exist_ok=True)
    config = directory / "input.toml"
    config.write_text(config_text(case, form, mode, cfl), encoding="utf-8")
    summary = directory / "summary.csv"
    summary.unlink(missing_ok=True)
    start = time.perf_counter()
    proc = subprocess.run([cli, config, "--output-dir", directory], capture_output=True, text=True,
                          env={**os.environ, **timing.LIMITS})
    if os.environ.get("ALPHA_RUN_LOG"):
        info = {}
        if summary.exists():
            with summary.open() as stream:
                info = next(csv.DictReader(stream), {})
        timing.log_run(directory, proc, info, time.perf_counter() - start)
    if not summary.exists():
        raise RuntimeError(proc.stderr or f"No summary for {config}")
    row = read_summary(directory, case, form, mode, cfl)
    if bool(proc.returncode) != (row["status"] == "failed"):
        raise RuntimeError(f"Inconsistent status for {config}")
    return row


def read_summary(directory, case, form, mode, cfl, machine=None):
    config = directory / "input.toml"
    if tomllib.loads(config.read_text()) != tomllib.loads(config_text(case, form, mode, cfl)):
        raise ValueError(f"Изменились настройки {config}")
    summary = directory / "summary.csv"
    with summary.open(encoding="utf-8") as file:
        row, = csv.DictReader(file)
    if row["status"] == "failed" and mode == "q0" and form == "internal":
        return row
    if row["status"] != "ok":
        raise ValueError(f"Ошибка расчёта {directory}")
    meta = dict(line.split("=", 1) for line in (directory / "timing.txt").read_text().splitlines())
    timing.check_case(meta, directory, machine)
    if float(row["cpu_s"]) != float(meta["integration_seconds"]):
        raise ValueError(f"Не совпало время {directory}")
    if (not all(math.isfinite(float(v)) for k, v in row.items()
                if k not in ("energy_form", "reason", "status"))
            or float(row["t"]) != float(row["t_end"]) or float(row["t"]) != CASES[case][0]
            or int(row["N"]) != 200 or float(row["CFL"]) != cfl or int(row["steps"]) <= 0
            or float(row["cpu_s"]) <= 0 or row["energy_form"] != form
            or (float(row["nu1"]), float(row["nu2"])) != VISCOSITY[mode]):
        raise ValueError(f"Inconsistent summary for {config}")
    return row


def failed_profiles(out, attempts, raw):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    failures = [r for r in attempts if r["status"] == "failed"]
    if not failures:
        return
    fig, axes = plt.subplots(len(failures), 1, figsize=(10, 2.5*len(failures)),
                             layout="constrained", squeeze=False)
    for ax, row in zip(axes[:, 0], failures):
        case, cfl = row["test"], float(row["CFL"])
        path = raw / "raw" / case / "q0" / f"cfl_{cfl}" / "internal" / "profile.csv"
        p = np.genfromtxt(path, delimiter=",", names=True)
        ax.plot(p["x"], p["rho"], color="#954151", label="q0")
        ax.plot(p["x"], p["rho_exact"], "k--", label="Точное")
        ax.set_title(f"{case}   ·   CFL = {cfl}   ·   последний принятый слой t = {float(row['t']):.8g}")
        ax.grid(alpha=0.2)
        ax.set_ylabel("Плотность ρ")
        ax.legend()
    axes[-1, 0].set_xlabel("x")
    fig.savefig(out / "failed_q0.png", dpi=150)
    plt.close(fig)


def plots(out, runs, cfl_by_case):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    colors = ["#954151", "#98721c", "#028072", "#305ab4"]
    for case, title in [("sod", "Сод"), ("toro3", "Торо-3")]:
        fig, panels = plt.subplots(3, 2, figsize=(13, 8), sharex="col", layout="constrained",
                                   gridspec_kw={"width_ratios": [2, 1]})
        axes, zoom = panels.T
        limits = (0.8, 0.875) if case == "sod" else (0.74, 0.8)
        axes[0].set_title("Вся область")
        zoom[0].set_title("Ударная волна с вязкостью")
        for idx, (mode, color) in enumerate(zip(VISCOSITY, colors)):
            folder = runs[case, mode, "internal"]
            profile = np.genfromtxt(folder / "profile.csv", names=True, delimiter=",")
            for ax, detail, key, label in zip(axes, zoom, ("rho", "u", "p"), ("Плотность ρ", "Скорость u", "Давление p")):
                window = (profile["x"] >= limits[0]) & (profile["x"] <= limits[1])
                ax.plot(profile["x"], profile[key], color=color, label=mode, lw=1.3)
                if idx == 0:
                    ax.plot(profile["x"], profile[key+"_exact"], "k--", lw=1.6,
                            label="Точное", zorder=5)
                    detail.plot(profile["x"][window], profile[key+"_exact"][window],
                                "k--", lw=1.5, zorder=5)
                else:
                    detail.plot(profile["x"][window], profile[key][window], color=color,
                                marker="o", markersize=3, lw=1.3)
                ax.grid(alpha=0.2)
                detail.grid(alpha=0.2)
                ax.set_ylabel(label)
        axes[0].legend(ncol=5, fontsize=9)
        axes[-1].set_xlabel("x")
        zoom[-1].set_xlabel("x")
        cfl = cfl_by_case[case]
        fig.suptitle(f"{title}   •   t = {CASES[case][0]}   •   N = 200   •   CFL = {cfl}   •   internal")
        fig.savefig(out / f"{case}_profiles.png", dpi=160)
        plt.close(fig)

    fig, axes = plt.subplots(2, 4, figsize=(14, 6), layout="constrained", sharey=True)
    for (case, mode, form), folder in runs.items():
        ax = axes[list(CASES).index(case), list(VISCOSITY).index(mode)]
        energy, error, time = np.loadtxt(folder / "diagnostics.csv", delimiter=",",
                                         skiprows=1, usecols=(8, 10, 0), unpack=True)
        stride = max(1, len(time)//4000)
        envelope = np.maximum.accumulate(np.abs(error)/energy[0])
        ax.plot(time[::stride], np.ma.masked_equal(envelope[::stride], 0), lw=1.5, label=form)
        ax.set_yscale("log")
        ax.set_title(f"{case}   ·   {mode}")
        ax.grid(alpha=0.2)
    axes[0, 0].legend(fontsize=8)
    fig.supxlabel("Время")
    fig.supylabel("Максимум |E − E₀ − W| / E₀ к моменту t")
    fig.savefig(out / "energy_balance.png", dpi=160)
    plt.close(fig)


def series(raw, cli=None, machine=None, out=None):
    """При заданном CLI выполняем серию, иначе читаем сохранённые попытки."""
    def case_result(folder, case, form, mode, cfl):
        if cli is not None:
            return run(cli, folder, case, form, mode, cfl)
        return read_summary(folder, case, form, mode, cfl, machine)

    runs, rows, balances, attempts = {}, [], [], []
    for case in CASES:
        case_cfl = None
        # Select one CFL on q0, then hold it fixed across the whole case.
        for mode in VISCOSITY:
            trials = (0.4, 0.2, 0.1, 0.05) if case_cfl is None else (case_cfl,)
            for cfl in trials:
                folder = raw / "raw" / case / mode / f"cfl_{cfl}"
                result = case_result(folder/"internal", case, "internal", mode, cfl)
                attempts.append(dict(test=case, scheme="cross_"+mode, **result))
                if result["status"] == "ok":
                    case_cfl = cfl
                    break
            else:
                raise RuntimeError(f"{case} {mode} did not reach t_end")
            row = {key: result.get(key, "") for key in COLUMNS}
            row.update(N=int(row["N"]), scheme="cross_"+mode, flux="none", test=case, CFL=cfl, t_end=CASES[case][0])
            rows.append(row)
            for form in FORMS:
                if form != "internal":
                    result = case_result(folder/form, case, form, mode, cfl)
                if result["status"] != "ok":
                    raise RuntimeError(f"{case} {mode} {form}: {result['reason']}")
                runs[case, mode, form] = folder/form
                balances.append(dict(test=case, scheme="cross_"+mode, **result))
    if len({(r["scheme"], r["flux"], r["test"], r["N"]) for r in rows}) != 8 or len(runs) != 24:
        raise RuntimeError("Incomplete cross series")
    if out is not None:
        out.mkdir(parents=True, exist_ok=True)
        write_csv(out/"attempts.csv", attempts)
        write_csv(out/"table.csv", rows, COLUMNS)
        write_csv(out/"energy_balance.csv", balances)
        failed_profiles(out, attempts, raw)
        plots(out, runs, {r["test"]: r["CFL"] for r in rows})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=ROOT/"build-zachet-release")
    parser.add_argument("--output", type=Path, default=ROOT/"results/cross")
    args = parser.parse_args()
    cli = args.build.resolve() / "cross-cli"
    out = args.output.resolve()
    series(out, cli=cli, out=out)


if __name__ == "__main__":
    main()
