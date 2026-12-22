"""Подготовка TOML и запуск solver-cli без графических зависимостей."""
import subprocess
import time

import timing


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
        if "flux" in problem["solver"]:
            text += f'flux = "{problem["solver"]["flux"]}"\n'
        text += f'scheme = "{scheme}"\ncfl = {cfl}\n'
    if problem["solver"].get("exact"):
        text += "\n[solver.exact]\n"
        for key, value in problem["solver"]["exact"].items():
            text += f"{key} = {value}\n"
    return text


def run(cli, config, directory, *, env=None, log_folder=None):
    directory.parent.mkdir(parents=True, exist_ok=True)
    path = directory.parent / f"{directory.name}.toml"
    path.write_text(config, encoding="utf-8")
    start = time.perf_counter()
    result = subprocess.run([cli, path, "--output-dir", directory], capture_output=True, text=True, env=env)
    metadata = directory / "run.txt"
    meta = dict(line.split("=", 1) for line in metadata.read_text().splitlines()) if metadata.exists() else {}
    if result.returncode:
        error = result.stderr.strip()
        meta["error"] = meta.get("error") or error
        if not meta.get("status") or "basic_ios" in error or "iostream" in error:
            meta["status"] = "input_or_io_error"
    timing.log_run(log_folder or directory, result, meta, time.perf_counter() - start)
    return meta
