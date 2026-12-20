import argparse
import csv
import hashlib
import json
import math
import os
import platform
import re
import statistics
import subprocess
import tomllib
from datetime import datetime
from pathlib import Path

from plot_toro_comparison import SCHEME_NAMES, config_text, plt


ROOT = Path(__file__).resolve().parent
SCHEMES = tuple(SCHEME_NAMES)
PROBLEMS = {"sod": "sod_fv.toml", "entropy": "entropy_wave.toml"}
COUNTERS = ("accepted_steps", "riemann_solves", "physical_flux_evaluations")
SUMMARY_FIELDS = (
    "problem", "scheme", "cells", "cfl", "status", "epsilon_n",
    "median_seconds", "min_seconds", "max_seconds", *COUNTERS,
    "tv_plus", "replacements", "error",
)
RAW_FIELDS = (
    "problem", "scheme", "cells", "cfl", "phase", "repeat", "status",
    "integration_seconds", "epsilon_n", *COUNTERS, "tv_plus", "replacements", "error",
)


def read_problem(filename):
    return tomllib.loads((ROOT / "configs" / filename).read_text(encoding="utf-8-sig"))


def save_table(path, rows, fields):
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def run_case(cli, problem, scheme, cells, cfl, config_path):
    config_path.write_text(config_text(problem, cells, scheme, cfl), encoding="utf-8")
    result = subprocess.run([str(cli), str(config_path)], capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(result.stderr.strip() or f"CLI exit code {result.returncode}")
    values = dict(re.findall(r"\b([a-z_]+)=([^,\r\n]+)", result.stdout))
    if values.get("operation_counts_match") != "1":
        raise RuntimeError("Actual operation counts differ from the formulas")
    measured = {key: int(values[key]) for key in (*COUNTERS, "replacements")}
    for key in ("integration_seconds", "epsilon_n", "tv_plus"):
        measured[key] = float(values[key])
        if not math.isfinite(measured[key]):
            raise RuntimeError(f"Non-finite {key}")
    if measured["integration_seconds"] <= 0 or measured["epsilon_n"] < 0:
        raise RuntimeError("Invalid integration time or density error")
    if float(values["t"]) != problem["domain"]["t"][1]:
        raise RuntimeError("Calculation did not reach the requested final time")
    return measured


def measure_case(cli, problem, scheme, cells, cfl, output, repeats):
    identity = {"problem": problem[0], "scheme": scheme, "cells": cells, "cfl": cfl}
    config_path = output / "inputs" / f"{problem[0]}_{scheme}_{cells}.toml"
    rows = []
    measurements = []
    for index in range(repeats + 1):
        row = {**identity, "phase": "warmup" if index == 0 else "measurement", "repeat": index}
        try:
            measured = run_case(cli, problem[1], scheme, cells, cfl, config_path)
            if measurements:
                for key in ("epsilon_n", *COUNTERS, "tv_plus", "replacements"):
                    if measured[key] != measurements[0][key]:
                        raise RuntimeError(f"Repeated calculation changed {key}")
            row.update(status="complete", error="", **measured)
            if index > 0:
                measurements.append(measured)
        except (RuntimeError, ValueError, KeyError) as error:
            row.update(status="failed", error=str(error))
            rows.append(row)
            return {**identity, "status": "failed", "error": str(error)}, rows
        rows.append(row)
    times = [measurement["integration_seconds"] for measurement in measurements]
    reference = measurements[0]
    summary = {
        **identity, "status": "complete", "epsilon_n": reference["epsilon_n"],
        "median_seconds": statistics.median(times), "min_seconds": min(times),
        "max_seconds": max(times), **{key: reference[key] for key in COUNTERS},
        "tv_plus": reference["tv_plus"], "replacements": reference["replacements"], "error": "",
    }
    return summary, rows


def plot_results(rows, output):
    titles = {"sod": "Задача Сода", "entropy": "Гладкая энтропийная волна"}
    for problem, title in titles.items():
        fig, ax = plt.subplots(figsize=(7, 5), layout="constrained")
        for scheme in SCHEMES:
            series = sorted(
                (row for row in rows if row["problem"] == problem
                 and row["scheme"] == scheme and row["status"] == "complete"),
                key=lambda row: row["cells"],
            )
            if series:
                ax.loglog([row["median_seconds"] for row in series],
                          [row["epsilon_n"] for row in series], "o-",
                          label=f"{SCHEME_NAMES[scheme]}, CFL={series[0]['cfl']:g}")
        ax.set(title=title, xlabel="Время интегрирования, с", ylabel="Ошибка плотности εN")
        ax.minorticks_off()
        ax.grid(True, which="major", alpha=0.3)
        ax.legend(fontsize=9)
        fig.savefig(output / f"{problem}_error_time.png", dpi=160)
        plt.close(fig)


def compare_toro(cli, output):
    rows = []
    for index in range(1, 6):
        problem = read_problem(f"toro_{index}.toml")
        errors = {}
        for scheme in SCHEMES[1:]:
            try:
                measured = run_case(cli, problem, scheme, 200, 0.45,
                                    output / "inputs" / f"toro_{index}_{scheme}.toml")
                errors[scheme] = measured["epsilon_n"]
            except (RuntimeError, ValueError, KeyError) as error:
                errors[scheme] = str(error)
        gk, gkr = (errors[scheme] for scheme in SCHEMES[1:])
        row = {"test": index, "cells": 200, "cfl": 0.45}
        if isinstance(gk, float) and isinstance(gkr, float):
            winner = "equal" if gk == gkr else SCHEMES[1] if gk < gkr else SCHEMES[2]
            row.update(epsilon_gk=gk, epsilon_gkr=gkr, more_accurate=winner,
                       status="complete", error="")
        else:
            row.update(epsilon_gk=gk if isinstance(gk, float) else "",
                       epsilon_gkr=gkr if isinstance(gkr, float) else "",
                       more_accurate="", status="failed", error=f"GK: {gk}; GKR: {gkr}")
        rows.append(row)
    save_table(output / "toro_comparison.csv", rows,
               ("test", "cells", "cfl", "epsilon_gk", "epsilon_gkr", "more_accurate", "status", "error"))
    return rows


def save_environment(build, cli, args, output):
    cache = {}
    for line in (build / "CMakeCache.txt").read_text(encoding="utf-8").splitlines():
        if re.match(r"CMAKE_(CXX_COMPILER|CXX_FLAGS|CXX_FLAGS_RELEASE|BUILD_TYPE):", line):
            key, value = line.split("=", 1)
            cache[key.split(":")[0]] = value
    if cache.get("CMAKE_BUILD_TYPE") != "Release":
        raise RuntimeError("Use a Release build for timing measurements")
    compiler = subprocess.run([cache["CMAKE_CXX_COMPILER"], "--version"],
                              capture_output=True, text=True, check=True).stdout.splitlines()[0]
    digest = hashlib.sha256()
    paths = sorted(path for path in (ROOT / "numerical-solver").rglob("*")
                   if path.is_file() and (path.suffix in (".cpp", ".hpp") or path.name == "CMakeLists.txt"))
    for path in paths:
        digest.update(path.relative_to(ROOT).as_posix().encode())
        digest.update(path.read_bytes())
    environment = {
        "started_at": datetime.now().astimezone().isoformat(),
        "platform": platform.platform(), "processor": platform.processor(),
        "logical_processors": os.cpu_count(), "python": platform.python_version(),
        "compiler": compiler, "build": cache, "source_sha256": digest.hexdigest(),
        "executable_sha256": hashlib.sha256(cli.read_bytes()).hexdigest(),
        "sizes": args.sizes, "repeats": args.repeats, "warmup_runs": 1,
        "cfl": dict(zip(SCHEMES, (args.cfl_godunov, args.cfl_gk, args.cfl_gkr))),
        "cfl_basis": "Sod admissible CFL values from the supplied part 3 documentation",
    }
    (output / "environment.json").write_text(json.dumps(environment, ensure_ascii=False, indent=2), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description="Замеры и графики части 5")
    parser.add_argument("--build", type=Path, default=ROOT / "build-benchmark")
    parser.add_argument("--output", type=Path, default=ROOT / "results" / "part5")
    parser.add_argument("--sizes", type=int, nargs="+", default=[100, 200, 400, 800, 1600, 3200])
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--cfl-godunov", type=float, default=1.0)
    parser.add_argument("--cfl-gk", type=float, default=0.4)
    parser.add_argument("--cfl-gkr", type=float, default=1.0)
    args = parser.parse_args()
    cfls = dict(zip(SCHEMES, (args.cfl_godunov, args.cfl_gk, args.cfl_gkr)))
    if args.repeats < 1 or not args.sizes or min(args.sizes) < 1:
        parser.error("Число повторов и размеры сеток должны быть положительными")
    if any(not math.isfinite(cfl) or cfl <= 0 for cfl in cfls.values()):
        parser.error("CFL должен быть положительным конечным числом")
    args.sizes = sorted(set(args.sizes))
    build = args.build.resolve()
    cli = build / ("solver-cli.exe" if os.name == "nt" else "solver-cli")
    if not cli.is_file():
        parser.error(f"Сначала соберите {cli}")
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    (output / "inputs").mkdir()
    save_environment(build, cli, args, output)
    summaries, raw = [], []
    for problem, filename in PROBLEMS.items():
        setup = (problem, read_problem(filename))
        for scheme in SCHEMES:
            for cells in args.sizes:
                print(f"{problem}: {scheme}, N={cells}, CFL={cfls[scheme]:g}", flush=True)
                summary, runs = measure_case(cli, setup, scheme, cells, cfls[scheme], output, args.repeats)
                summaries.append(summary)
                raw.extend(runs)
                save_table(output / "measurements.csv", raw, RAW_FIELDS)
                save_table(output / "summary.csv", summaries, SUMMARY_FIELDS)
                if summary["status"] == "failed":
                    print(f"  FAILED: {summary['error']}", flush=True)
    plot_results(summaries, output)
    comparison = compare_toro(cli, output)
    failures = sum(row["status"] != "complete" for row in (*summaries, *comparison))
    print(f"Результаты: {output}")
    print(f"Серий замеров: {len(summaries)}. Тестов сравнения: {len(comparison)}. Сбоев: {failures}.")
    return int(failures > 0)


if __name__ == "__main__":
    raise SystemExit(main())
