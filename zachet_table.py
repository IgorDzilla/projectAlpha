"""Расчёт зачётных серий и проверка results/table.csv."""
import argparse
import csv
import math
import os
import shutil
import timing
from pathlib import Path
import tempfile
import tomllib

import transport_series as linear
from scripts import run_cross as cross
from solver_run import config_text, run

ROOT = Path(__file__).resolve().parent
TABLE = ROOT / "results/table.csv"
FIELDS = "scheme flux test N CFL t_end L1 Linf cpu_s steps TV_growth".split()
# Зачётная нумерация отличается от практики §15. x0, время, (rho,u,p) слева и справа.
RIEMANN = {
    "sod": (.5, .2, (1., 0., 1.), (.125, 0., .1)),
    "toro1": (.3, .2, (1., .75, 1.), (.125, 0., .1)),
    "toro2": (.5, .15, (1., -2., .4), (1., 2., .4)),
    "toro3": (.5, .012, (1., 0., 1000.), (1., 0., .01)),
    "toro4": (.4, .035, (5.99924, 19.5975, 460.894), (5.99242, -6.19633, 46.095)),
    "toro5": (.8, .012, (1., -19.59745, 1000.), (1., -19.59745, .01)),
}
METHODS = {"godunov": ("godunov", .9), "gk": ("godunov_kolgan", .4),
           "gkr": ("godunov_kolgan_rodionov", .8)}
SIZES = {"smooth": (20, 40, 80, 160), "sod": (50, 100, 200, 400, 800),
         **{t: (100, 200) for t in RIEMANN if t != "sod"}}
TRANSPORT = {"lin_sine", "adv_step", "adv_sin2"}
EULER = set(METHODS) | {"semenov", "eno3", "weno5", "maccormack"}
NAMES = {
    "scheme": EULER | set(linear.SCHEMES) | set("""cross_q0 cross_q1 cross_q2 cross_q12 maccormack_k0
        lin_godunov lin_minmod lin_vanleer semenov_s0 semenov_mm semenov_vl semenov_sim""".split()),
    "flux": set("exact roe roe_nofix osher hll hllc none".split()),
    "test": set(SIZES) | TRANSPORT | {"hopf", "recon_sin"},
}


def problem(test):
    template = "entropy_wave" if test == "smooth" else "sod_fv"
    data = tomllib.loads((ROOT / f"configs/{template}.toml").read_text())
    data["solver"]["flux"] = "exact"
    if test in RIEMANN:
        x0, end, left, right = RIEMANN[test]
        data["domain"]["t"] = [0., end]
        data["initials"]["discontinuity"] = x0
        for side, state in (("left", left), ("right", right)):
            data["initials"][side] = dict(zip(("density", "velocity", "pressure"), state))
    return data


def series():
    for scheme, (internal, cfl) in METHODS.items():
        for test, sizes in SIZES.items():
            for n in sizes:
                yield scheme, internal, test, n, .4 if test == "smooth" else cfl


RAW = ROOT / "results/zachet"
REFERENCE_POINTS = 4000


def calculate_case(folder, config, cli="solver-cli"):
    folder.mkdir(parents=True, exist_ok=True)
    # CLI требует пустой каталог. Заменяем только выходные файлы успешного запуска.
    with tempfile.TemporaryDirectory(dir=folder.parent) as tmp:
        output = Path(tmp) / folder.name
        meta = run(ROOT / "build" / cli, config, output, env={**os.environ, **timing.LIMITS})
        if meta.get("status") != "complete" or meta.get("error"):
            raise ValueError(f"{folder}: {meta.get('error', meta.get('status'))}")
        if cli == "transport-cli" or meta.get("method") == "finite_volume":
            timing.validate_run(meta, folder)
        files = ["solution.csv", "run.txt"]
        if cli == "transport-cli":
            files.append("history.csv")
        for name in files:
            (output / name).replace(folder / name)
        output.with_suffix(".toml").replace(folder.with_suffix(".toml"))
        return meta


def calculate_transport():
    raw = RAW / "linear"
    raw.mkdir(parents=True, exist_ok=True)
    marker = raw / ".incomplete"
    marker.touch()
    for scheme, profile, n in linear.series():
        calculate_case(raw / scheme / profile / str(n),
                       linear.config_text(scheme, profile, n), "transport-cli")
    marker.unlink()
    print(f"Расчётов переноса: {sum(1 for _ in linear.series())}")


def calculate():
    RAW.mkdir(parents=True, exist_ok=True)
    # При сбое между запусками не смешиваем старые и новые результаты.
    marker = RAW / ".incomplete"
    marker.touch()
    count = 0
    for scheme, internal, test, n, cfl in series():
        meta = calculate_case(RAW / scheme / test / str(n), config_text(problem(test), n, internal, cfl))
        count += 1
    machine = timing.describe(ROOT / "build", meta, count, len(list(linear.series())),
                              len(cross.CASES)*len(cross.VISCOSITY)*len(cross.FORMS))
    for test in RIEMANN:
        calculate_case(RAW / "exact" / test, config_text(problem(test), REFERENCE_POINTS))
    calculate_transport()
    cross.series(RAW / "cross", cli=ROOT / "build/cross-cli")
    print("Крест: 24 расчёта, 8 основных строк")
    (RAW / "machine.txt").write_text(machine)
    marker.unlink()
    print(f"Расчётов газа: {sum(1 for _ in series())}, точных профилей: {len(RIEMANN)}")


def check_machine(path):
    machine = timing.read_machine(path)
    counts = {"gas_runs": len(list(series())), "transport_runs": len(list(linear.series())),
              "cross_runs": len(cross.CASES)*len(cross.VISCOSITY)*len(cross.FORMS)}
    counts["runs"] = sum(counts.values())
    if any(int(machine.get(key, 0)) != count for key, count in counts.items()):
        raise ValueError("Изменился состав серии. Повторите make all")
    return machine


def collect(cross_output=None):
    if (RAW / ".incomplete").exists():
        raise ValueError("Серия прервана. Повторите make run")
    machine = check_machine(RAW / "machine.txt")
    for scheme, internal, test, n, cfl in series():
        folder = RAW / scheme / test / str(n)
        expected = config_text(problem(test), n, internal, cfl)
        actual = tomllib.loads(folder.with_suffix(".toml").read_text())
        # Старые конфигурации v4 всегда использовали точный поток.
        actual["solver"].setdefault("flux", "exact")
        if actual != tomllib.loads(expected):
            raise ValueError(f"Изменились параметры {folder}, повторите расчёт")
        meta = dict(line.split("=", 1) for line in (folder / "run.txt").read_text().splitlines())
        if timing.validate_run(meta, folder) != machine["thread_check"]:
            raise ValueError(f"{folder}: условия замера отличаются от machine.txt")
        end = problem(test)["domain"]["t"][1]
        if (meta["status"] != "complete" or meta["scheme"] != internal
                or meta.get("flux", "exact") != "exact"
                or int(meta["cells"]) != n or float(meta["cfl"]) != cfl
                or float(meta["final_time"]) != end or meta["compiler"] != machine["compiler"]):
            raise ValueError(f"Несоответствие параметров или незавершённый расчёт {folder}")
        length = float(meta["x_max"]) - float(meta["x_min"])
        yield dict(zip(FIELDS, (scheme, "exact", test, n, cfl, end,
                               length * float(meta["epsilon_n"]), meta["linf"],
                               meta["integration_seconds"], meta["accepted_steps"], "")))
    yield from linear.collect(RAW / "linear", machine)
    yield from cross.series(RAW / "cross", machine=machine, out=cross_output)

def read_table(path):
    rows = {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        names = reader.fieldnames or []
        if not set(FIELDS) <= set(names) or len(names) != len(set(names)):
            raise ValueError("Неверный заголовок CSV")
        for i, row in enumerate(reader, 2):
            try:
                if None in row or None in row.values():
                    raise ValueError("неверное количество полей")
                for key, allowed in NAMES.items():
                    if row[key] not in allowed:
                        raise ValueError(f"{key}={row[key]}")
                recon = row["test"] == "recon_sin"
                for key in FIELDS[3:]:
                    if key == "TV_growth" and not row[key] and row["test"] not in TRANSPORT:
                        continue
                    value = int(row[key]) if key in ("N", "steps") else float(row[key])
                    positive = key in ("N", "cpu_s") or (not recon and key in ("steps", "CFL", "t_end"))
                    if (not math.isfinite(value) or (positive and value <= 0)
                            or (key != "TV_growth" and value < 0)):
                        raise ValueError(f"{key}={value}")
                key = (row["scheme"], row["flux"], row["test"], int(row["N"]),
                       float(row["CFL"]), float(row["t_end"]))
                if key in rows:
                    raise ValueError(f"повтор расчёта {key}")
                rows[key] = row
            except ValueError as exc:
                raise ValueError(f"строка {i}: {exc}") from exc
    if not rows:
        raise ValueError("Нет расчётов")
    return rows


def update(path, fresh=None):
    # При пересчёте сохраняем строки других методов и дополнительные столбцы.
    existing = read_table(path) if path.exists() else {}
    if fresh is None:
        fresh = list(collect())
    keys = {(r["scheme"], r["flux"], r["test"], r["N"], r["CFL"], r["t_end"]) for r in fresh}
    retained = [r for k, r in existing.items() if k not in keys]
    fields = list(next(iter(existing.values()))) if existing else FIELDS
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        temp = Path(tmp.name)
    try:
        with temp.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(fresh + retained)
        read_table(temp)
        temp.chmod(0o644)
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def check_current(rows):
    for scheme, _, test, n, cfl in series():
        end = problem(test)["domain"]["t"][1]
        if (scheme, "exact", test, n, cfl, end) not in rows:
            raise ValueError(f"Пропущен расчёт {scheme} {test} N={n}, CFL={cfl}")
    for scheme, minimum in (("godunov", .85), ("gkr", 1.8)):
        errors = sorted((n, float(r["L1"])) for (s, f, t, n, c, end), r in rows.items()
                        if (s, f, t, c, end) == (scheme, "exact", "smooth", .4, 1.))
        (n1, e1), (n2, e2) = errors[-2:]
        if min(e1, e2) <= 0:
            raise ValueError(f"{scheme}: нулевая ошибка, порядок не определён")
        order = math.log(e1/e2) / math.log(n2/n1)
        print(f"{scheme} smooth N={n1},{n2}: p={order:.4f}, минимум {minimum}")
        if order < minimum:
            raise ValueError(f"{scheme}: порядок ниже порога")
    linear.check(rows)
    for case, (end, *_) in cross.CASES.items():
        for mode in cross.VISCOSITY:
            if not any((s, f, t, n, time) == ("cross_"+mode, "none", case, 200, end)
                       for s, f, t, n, _, time in rows):
                raise ValueError(f"Нет расчёта креста {case} {mode}")
    missing = EULER - {r["scheme"] for r in rows.values() if r["test"] == "smooth" and r["N"] == "160"}
    if missing:
        print("Ещё нужны для 6.1 на N=160:", ", ".join(sorted(missing)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["run", "collect", "check", "all", "transport"])
    args = parser.parse_args()
    if args.action == "transport":
        calculate_transport()
    if args.action in ("run", "all"):
        calculate()
    if args.action in ("collect", "all"):
        update(TABLE)
        destination = TABLE.parent / "compare"
        destination.mkdir(exist_ok=True)
        shutil.copyfile(RAW / "machine.txt", destination / "machine.txt")
    if args.action not in ("run", "transport"):
        check_machine(TABLE.parent / "compare/machine.txt")
        rows = read_table(TABLE)
        print(f"Формат верен, расчётов: {len(rows)}")
        check_current(rows)
