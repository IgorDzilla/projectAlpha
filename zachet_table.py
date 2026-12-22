"""Расчёт зачётных серий и проверка results/table.csv."""
import argparse
from dataclasses import dataclass
import csv
import math
import os
import shutil
import statistics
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


@dataclass(frozen=True)
class Method:
    internal: str
    label: str
    cfl: float
    minimum_order: float | None = None
    flux: str = "exact"


CATALOG = {
    "godunov": Method("godunov", "Годунов", .9, .85),
    "gk": Method("godunov_kolgan", "ГК", .4),
    "gkr": Method("godunov_kolgan_rodionov", "ГКР", .8, 1.8),
    "semenov": Method("semenov", "Семёнов", .4),
    "eno3": Method("eno3", "ENO-3", .4, 2.7, "hllc"),
    "weno5": Method("weno5", "WENO-5", .4, 4.5, "hllc"),
    "maccormack": Method("maccormack", "Мак-Кормак", .8, 1.8, "none"),
}
METHODS = tuple(CATALOG)
SIZES = {"smooth": (20, 40, 80, 160), "sod": (50, 100, 200, 400, 800),
         **{t: (100, 200) for t in RIEMANN if t != "sod"}}
TRANSPORT = {"lin_sine", "adv_step", "adv_sin2"}
EULER = set(CATALOG)
NAMES = {
    "scheme": EULER | set(linear.SCHEMES) | set("""cross_q0 cross_q1 cross_q2 cross_q12 maccormack_k0
        lin_godunov lin_minmod lin_vanleer semenov_s0 semenov_mm semenov_vl semenov_sim""".split()),
    "flux": set("exact roe roe_nofix osher hll hllc none".split()),
    "test": set(SIZES) | TRANSPORT | {"hopf", "recon_sin"},
}


FLUXES = ("exact", "roe", "osher", "hll", "hllc")
RIEMANN_FIRST_STEP_FAILURES = {("roe", "toro2"): 49, ("osher", "toro3"): 50}


def problem(test, flux="exact"):
    template = "entropy_wave" if test == "smooth" else "sod_fv"
    data = tomllib.loads((ROOT / f"configs/{template}.toml").read_text())
    data["solver"]["flux"] = flux
    if test in RIEMANN:
        x0, end, left, right = RIEMANN[test]
        data["domain"]["t"] = [0., end]
        data["initials"]["discontinuity"] = x0
        for side, state in (("left", left), ("right", right)):
            data["initials"][side] = dict(zip(("density", "velocity", "pressure"), state))
    return data


def case_cfl(scheme, test, n):
    if test == "smooth":
        # CLI умножает CFL на dx. Для WENO-5 нужен шаг порядка dx^(5/3).
        return .4 * (1 / n)**(2/3) if scheme == "weno5" else .4
    if scheme == "maccormack":
        return {"toro2": .2, "toro3": .4}.get(test, CATALOG[scheme].cfl)
    # §22: на Торо-2 WENO-5 требует уменьшенного шага.
    if scheme == "weno5" and test == "toro2":
        return .2
    return CATALOG[scheme].cfl


def comparison_series(schemes):
    for scheme in schemes:
        method = CATALOG[scheme]
        for test, sizes in SIZES.items():
            for n in sizes:
                yield scheme, method.internal, test, n, case_cfl(scheme, test, n), method.flux


def series():
    yield from comparison_series(METHODS)
    for flux in FLUXES[1:]:
        for test in RIEMANN:
            yield "godunov", CATALOG["godunov"].internal, test, 100, CATALOG["godunov"].cfl, flux


def gas_folder(scheme, test, n, flux):
    base = RAW / scheme if flux == CATALOG[scheme].flux else RAW / scheme / flux
    return base / test / str(n)


def known_failure(meta, flux, test):
    cell = RIEMANN_FIRST_STEP_FAILURES.get((flux, test))
    return (cell is not None and meta.get("status") == "failed"
            and meta.get("accepted_steps") == "0" and meta.get("final_time") == "0"
            and meta.get("error", "").startswith(f"finite-volume run after t=0: cell {cell} at t=")
            and meta["error"].endswith("Euler state requires finite velocity and positive finite density/pressure"))


RAW = ROOT / "results/zachet"
REFERENCE_POINTS = 4000


def toml(folder):
    # Имя каталога может содержать точку (kappa=0.5), поэтому не with_suffix.
    return folder.parent / f"{folder.name}.toml"


def calculate_case(folder, config, cli="solver-cli", *, flux=None, test=None):
    folder.mkdir(parents=True, exist_ok=True)
    # CLI требует пустой каталог. Для известного отказа сохраняем только метаданные.
    with tempfile.TemporaryDirectory(dir=folder.parent) as tmp:
        output = Path(tmp) / folder.name
        meta = run(ROOT / "build" / cli, config, output, env={**os.environ, **timing.LIMITS})
        if known_failure(meta, flux, test):
            (folder / "solution.csv").unlink(missing_ok=True)
            (output / "run.txt").replace(folder / "run.txt")
            toml(output).replace(toml(folder))
            return meta
        if meta.get("status") != "complete" or meta.get("error"):
            raise ValueError(f"{folder}: {meta.get('error', meta.get('status'))}")
        if cli == "transport-cli" or meta.get("method") == "finite_volume":
            timing.validate_run(meta, folder)
        files = ["solution.csv", "run.txt"]
        if cli == "transport-cli":
            files.append("history.csv")
        for name in files:
            (output / name).replace(folder / name)
        toml(output).replace(toml(folder))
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
    for scheme, internal, test, n, cfl, flux in series():
        result = calculate_case(gas_folder(scheme, test, n, flux),
                                config_text(problem(test, flux), n, internal, cfl),
                                flux=flux, test=test)
        if result["status"] == "failed":
            print(f"{flux} {test}: {result['error']}")
            continue
        meta = result
        count += 1
    machine = timing.describe(ROOT / "build", meta, count, len(list(linear.series())),
                              len(cross.CASES)*len(cross.VISCOSITY)*len(cross.FORMS))
    machine += f"gas_failures={len(list(series())) - count}\n"
    for test in RIEMANN:
        calculate_case(RAW / "exact" / test, config_text(problem(test), REFERENCE_POINTS))
    calculate_transport()
    cross.series(RAW / "cross", cli=ROOT / "build/cross-cli")
    print("Крест: 24 расчёта, 8 основных строк")
    (RAW / "machine.txt").write_text(machine)
    marker.unlink()
    print(f"Успешных расчётов газа: {count} из {len(list(series()))}, точных профилей: {len(RIEMANN)}")


def check_machine(path, *, full_series=True):
    machine = timing.read_machine(path)
    failed = int(machine["gas_failures"])
    if not 0 <= failed <= len(RIEMANN_FIRST_STEP_FAILURES):
        raise ValueError("Неверное число отказов газа")
    gas_runs = len(list(series())) - failed if full_series else int(machine["gas_runs"])
    counts = {"gas_runs": gas_runs, "transport_runs": len(list(linear.series())),
              "cross_runs": len(cross.CASES)*len(cross.VISCOSITY)*len(cross.FORMS)}
    counts["runs"] = sum(counts.values())
    if any(int(machine.get(key, 0)) != count for key, count in counts.items()):
        raise ValueError("Изменился состав серии. Повторите make all")
    return machine


def collect(cross_output=None, failures=None):
    if (RAW / ".incomplete").exists():
        raise ValueError("Серия прервана. Повторите make run")
    machine = check_machine(RAW / "machine.txt")
    rejected = []
    for scheme, internal, test, n, cfl, flux in series():
        folder = gas_folder(scheme, test, n, flux)
        expected = config_text(problem(test, flux), n, internal, cfl)
        actual = tomllib.loads(folder.with_suffix(".toml").read_text())
        # Старые конфигурации v4 всегда использовали точный поток.
        actual["solver"].setdefault("flux", "exact")
        if actual != tomllib.loads(expected):
            raise ValueError(f"Изменились параметры {folder}, повторите расчёт")
        meta = dict(line.split("=", 1) for line in (folder / "run.txt").read_text().splitlines())
        end = problem(test)["domain"]["t"][1]
        if (meta["scheme"] != internal or meta.get("flux", "exact") != flux
                or int(meta["cells"]) != n or float(meta["cfl"]) != cfl
                or float(meta["t_end"]) != end):
            raise ValueError(f"Несоответствие параметров {folder}")
        if known_failure(meta, flux, test):
            timing.check_case(meta, folder, machine)
            rejected.append(dict(scheme=scheme, flux=flux, test=test, N=n, CFL=cfl,
                                 t_end=end, final_time=meta["final_time"],
                                 cpu_s=meta["integration_seconds"], error=meta["error"]))
            continue
        if meta["status"] != "complete" or meta.get("error"):
            raise ValueError(f"Незавершённый расчёт {folder}")
        if not (folder / "solution.csv").is_file():
            raise FileNotFoundError(folder / "solution.csv")
        if timing.validate_run(meta, folder) != machine["thread_check"]:
            raise ValueError(f"{folder}: условия замера отличаются от machine.txt")
        if float(meta["final_time"]) != end or meta["compiler"] != machine["compiler"]:
            raise ValueError(f"Несоответствие параметров или незавершённый расчёт {folder}")
        length = float(meta["x_max"]) - float(meta["x_min"])
        yield dict(zip(FIELDS, (scheme, flux, test, n, cfl, end,
                               length * float(meta["epsilon_n"]), meta["linf"],
                               meta["integration_seconds"], meta["accepted_steps"], "")))
    if len(rejected) != int(machine["gas_failures"]):
        raise ValueError("Число отказов не совпадает с machine.txt")
    if failures is not None:
        failures.extend(rejected)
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
                failed = (row["steps"] == "0" and row["scheme"] == "godunov"
                          and int(row["N"]) == 100
                          and float(row["CFL"]) == CATALOG["godunov"].cfl
                          and (row["flux"], row["test"]) in RIEMANN_FIRST_STEP_FAILURES)
                for key in FIELDS[3:]:
                    if failed and key in ("L1", "Linf"):
                        if row[key]:
                            raise ValueError(f"{key} должен быть пустым для отказа")
                        continue
                    if failed and (key == "steps" or (key == "cpu_s" and not row[key])):
                        continue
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


FAILURE_FIELDS = "scheme flux test N CFL t_end final_time cpu_s error".split()


def write_failures(directory, failures):
    with (directory / "riemann_failures.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FAILURE_FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(failures)


def update(path, fresh=None, failures=()):
    if fresh is None:
        failures = []
        fresh = list(collect(failures=failures))
    # При пересчёте сохраняем строки других методов и дополнительные столбцы.
    existing = read_table(path) if path.exists() else {}
    failure_rows = [{**{key: r[key] for key in FIELDS[:6]}, "steps": 0, "cpu_s": r["cpu_s"]}
                    for r in failures]
    keys = {(r["scheme"], r["flux"], r["test"], r["N"], r["CFL"], r["t_end"])
            for r in [*fresh, *failure_rows]}
    retained = [r for k, r in existing.items() if k not in keys]
    fields = list(next(iter(existing.values()))) if existing else FIELDS
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        temp = Path(tmp.name)
    try:
        with temp.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(fresh + retained + failure_rows)
        read_table(temp)
        temp.chmod(0o644)
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def check_current(rows, failures=()):
    rejected = {}
    for r in failures:
        if (r["scheme"] != "godunov" or int(r["N"]) != 100
                or float(r["CFL"]) != CATALOG["godunov"].cfl
                or float(r["final_time"]) != 0.0
                or (r["flux"], r["test"]) not in RIEMANN_FIRST_STEP_FAILURES
                or not r["error"]):
            raise ValueError("Неожиданный отказ решателя")
        key = (r["scheme"], r["flux"], r["test"], int(r["N"]), float(r["CFL"]), float(r["t_end"]))
        rejected[key] = float(r["cpu_s"])
    recorded_failures = {key: float(row["cpu_s"]) if row["cpu_s"] else None
                         for key, row in rows.items() if not row["L1"]}
    if recorded_failures != rejected:
        raise ValueError("Строки отказов не совпадают с журналом")
    for scheme, _, test, n, cfl, flux in series():
        end = problem(test)["domain"]["t"][1]
        key = (scheme, flux, test, n, cfl, end)
        if key not in rows:
            raise ValueError(f"Пропущен расчёт {scheme} {flux} {test} N={n}, CFL={cfl}")
    total = len(FLUXES) * len(RIEMANN)
    print(f"4.7: {total-len(rejected)}/{total} успешных сочетаний, отказов: {len(rejected)}")
    for scheme in METHODS:
        method = CATALOG[scheme]
        minimum = method.minimum_order
        if minimum is None:
            continue
        errors = [(n, float(rows[scheme, method.flux, "smooth", n,
                                 case_cfl(scheme, "smooth", n), 1.]["L1"]))
                  for n in SIZES["smooth"]]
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
    missing = EULER - set(METHODS)
    if missing:
        print("Для раздела 6 осталось подключить:", ", ".join(sorted(missing)))


def coverage(rows):
    """Учитываем только строки текущего сравнения, без дополнительных потоков 4.7."""
    for scheme in CATALOG:
        present = {(test, n) for name, test, n in rows if name == scheme}
        curves = sum(all((test, n) in present for n in SIZES[test])
                     for test in ("smooth", "sod"))
        yield dict(scheme=scheme, smooth=sum(("smooth", n) in present for n in SIZES["smooth"]),
                   sod_200=int(("sod", 200) in present),
                   toro_100_200=sum((t, n) in present for t in RIEMANN if t != "sod"
                                    for n in SIZES[t]),
                   sod_grids=sum(("sod", n) in present for n in SIZES["sod"]),
                   work_precision_curves=curves)


def run_riemann_comparison(cli, repeats):
    """Пересчитывает пункт 4.7 на одной машине и обновляет только его строки."""
    from process_results import compare_fluxes

    cli = cli.resolve()
    if not cli.is_file() or repeats < 1:
        raise ValueError("Для 4.7 нужны собранный solver-cli и хотя бы один повтор замера")
    n, cfl = 100, CATALOG["godunov"].cfl
    env = {**os.environ, **timing.LIMITS}
    fresh, failures = [], []
    reference_meta = None
    with tempfile.TemporaryDirectory() as temp:
        for flux in FLUXES:
            for test, (_, end, _, _) in RIEMANN.items():
                folder = Path(temp) / flux / test
                config = config_text(problem(test, flux), n, "godunov", cfl)
                identity = dict(scheme="godunov", flux=flux, test=test, N=n, CFL=cfl, t_end=end)
                times = []
                failed = False
                for repeat in range(repeats + 1):
                    output = folder / f"repeat-{repeat}"
                    meta = run(cli, config, output, env=env)
                    rejected = known_failure(meta, flux, test)
                    if repeat == 0:
                        failed = rejected
                    if (rejected != failed or meta["flux"] != flux or
                            int(meta["cells"]) != n or float(meta["cfl"]) != cfl or
                            (not failed and (meta.get("status") != "complete" or meta.get("error")
                                             or float(meta["final_time"]) != end))):
                        raise ValueError(f"{flux} {test}: {meta.get('error', 'неверный результат расчёта')}")
                    thread_check = timing.validate_run(meta, output)
                    if reference_meta is None:
                        reference_meta = meta
                        reference_thread_check = thread_check
                    if meta["compiler"] != reference_meta["compiler"] or thread_check != reference_thread_check:
                        raise ValueError("Условия замеров 4.7 изменились")
                    if repeat == 0:
                        warmup = meta
                    else:
                        keys = ("final_time", "error", "accepted_steps") if failed else (
                            "epsilon_n", "linf", "accepted_steps")
                        for key in keys:
                            if meta[key] != warmup[key]:
                                raise ValueError(f"{flux} {test}: повтор изменил {key}")
                        times.append(float(meta["integration_seconds"]))
                if failed:
                    failures.append({**identity, "final_time": warmup["final_time"],
                                     "cpu_s": statistics.median(times), "error": warmup["error"]})
                    print(f"{flux} {test}: отказ, время до отказа {failures[-1]['cpu_s']:.6g} с")
                else:
                    length = float(warmup["x_max"]) - float(warmup["x_min"])
                    fresh.append({**identity, "L1": length * float(warmup["epsilon_n"]),
                                  "Linf": warmup["linf"], "cpu_s": statistics.median(times),
                                  "steps": warmup["accepted_steps"], "TV_growth": ""})
                    print(f"{flux} {test}: L1={fresh[-1]['L1']:.6g}, steps={warmup['accepted_steps']}")

    destination = TABLE.parent / "compare"
    with tempfile.TemporaryDirectory(dir=destination) as temp:
        staged = Path(temp)
        staged_table = staged / TABLE.name
        shutil.copyfile(TABLE, staged_table)
        update(staged_table, fresh, failures)
        check_current(read_table(staged_table), failures)
        compare_fluxes(staged, fresh)
        write_failures(staged, failures)
        machine = timing.describe(cli.parent, reference_meta, len(fresh), 0, 0)
        machine = machine.replace("repeats_per_case=1\n", f"repeats_per_case={repeats}\n")
        machine += (f"gas_failures={len(failures)}\n"
                    f"comparison_scope=4.7; Godunov, N={n}, CFL={cfl}\n"
                    "warmup_runs=1\ncpu_s_statistic=median\n")
        (staged / "riemann_machine.txt").write_text(machine, encoding="utf-8")
        staged_table.replace(TABLE)
        for name in ("riemann.csv", "riemann.png", "riemann_failures.csv", "riemann_machine.txt"):
            (staged / name).replace(destination / name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["run", "collect", "check", "all", "transport", "riemann"])
    parser.add_argument("--cli", type=Path, default=ROOT / "build" / ("solver-cli.exe" if os.name == "nt" else "solver-cli"))
    parser.add_argument("--repeats", type=int, default=5)
    args = parser.parse_args()
    if args.action == "riemann":
        run_riemann_comparison(args.cli, args.repeats)
        raise SystemExit(0)
    if args.action == "transport":
        calculate_transport()
    if args.action in ("run", "all"):
        calculate()
    if args.action in ("collect", "all"):
        failures = []
        update(TABLE, list(collect(failures=failures)), failures)
        destination = TABLE.parent / "compare"
        destination.mkdir(exist_ok=True)
        write_failures(destination, failures)
        shutil.copyfile(RAW / "machine.txt", destination / "machine.txt")
        (destination / "riemann_machine.txt").unlink(missing_ok=True)
    if args.action not in ("run", "transport"):
        destination = TABLE.parent / "compare"
        with (destination / "riemann_failures.csv").open() as f:
            failures = list(csv.DictReader(f))
        riemann_machine = destination / "riemann_machine.txt"
        machine = check_machine(destination / "machine.txt", full_series=not riemann_machine.exists())
        if riemann_machine.exists():
            machine = timing.read_machine(riemann_machine)
            if int(machine["gas_runs"]) + len(failures) != len(FLUXES) * len(RIEMANN):
                raise ValueError("Не совпадает состав отдельной серии 4.7")
        if len(failures) != int(machine["gas_failures"]):
            raise ValueError("Неверное число отказов")
        rows = read_table(TABLE)
        print(f"Формат верен, строк: {len(rows)}")
        check_current(rows, failures)
