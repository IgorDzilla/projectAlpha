"""Условия измерения cpu_s для зачётных серий."""
from datetime import datetime
import math
import os
from pathlib import Path
import platform

LIMITS = {key: "1" for key in ("OMP_NUM_THREADS", "OMP_THREAD_LIMIT",
                               "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS")}


def validate_run(meta, folder):
    if meta.get("build_type") != "Release" or not meta.get("compiler"):
        raise ValueError(f"{folder}: требуется сборка Release, повторите make run")
    if meta.get("timing_includes_io", meta.get("timing_includes_history")) != "0":
        raise ValueError(f"{folder}: замер с --history включает ввод-вывод")
    seconds = float(meta["integration_seconds"])
    if not math.isfinite(seconds) or seconds <= 0:
        raise ValueError(f"{folder}: недопустимое время интегрирования {seconds}")
    counts = (meta.get("threads_before"), meta.get("threads_after"))
    if counts == ("-1", "-1"):
        return "environment limits only (no OS thread counter)"
    if counts != ("1", "1"):
        raise ValueError(f"{folder}: один поток не подтверждён, получено {counts}")
    return "/proc/self/status before and after each time loop"


def check_case(meta, folder, machine):
    method = validate_run(meta, folder)
    if machine and (method != machine["thread_check"] or meta["compiler"] != machine["compiler"]):
        raise ValueError(f"{folder}: условия замера отличаются от machine.txt")


def describe(build, meta, count, transport, cross):
    cpu = platform.processor() or platform.machine()
    info = Path("/proc/cpuinfo")
    if info.is_file():
        cpu = next((line.split(":", 1)[1].strip() for line in info.read_text().splitlines()
                    if line.startswith("model name")), cpu)
    flags = build / "CMakeFiles/euler-app.dir/flags.make"
    data = {
        "measured_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "os": platform.platform(), "architecture": platform.machine(),
        "cpu": cpu, "logical_cpus": os.cpu_count(),
        "compiler": meta["compiler"], "build_type": meta["build_type"],
        "timer": "std::chrono::steady_clock (seconds)",
        "scope": "time loop including in-memory diagnostics; no file I/O or reference metrics",
        "runs": count + transport + cross, "gas_runs": count,
        "transport_runs": transport, "cross_runs": cross, "repeats_per_case": 1,
        "threads": 1, "thread_check": validate_run(meta, build),
        **LIMITS,
    }
    if flags.exists():
        for line in flags.read_text().splitlines():
            if line.startswith("CXX_FLAGS ="):
                data["cxx_flags"] = line.split("=", 1)[1].strip()
    mem = Path("/proc/meminfo")
    if mem.is_file():
        data["memory"] = mem.read_text().splitlines()[0].split(":", 1)[1].strip()
    return "".join(f"{key}={value}\n" for key, value in data.items())


def read_machine(path):
    if not path.is_file():
        raise ValueError(f"Нет {path}. Повторите make run и make plot")
    data = dict(line.split("=", 1) for line in path.read_text().splitlines())
    if (data.get("build_type") != "Release" or data.get("threads") != "1"
            or not all(data.get(k) for k in ("cpu", "compiler", "os", "timer", "runs", "thread_check"))):
        raise ValueError(f"{path}: неполные или неверные сведения о замерах")
    return data
