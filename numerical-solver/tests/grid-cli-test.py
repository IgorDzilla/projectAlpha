"""Exercise TOML dispatch, persisted layers and run status through solver-cli."""
import csv
import math
import subprocess
import sys
import tempfile
from pathlib import Path

cli, fixture = map(Path, sys.argv[1:])
source = fixture.read_text()
schemes = ("godunov", "godunov_kolgan", "godunov_kolgan_rodionov")

with tempfile.TemporaryDirectory() as temp:
    root = Path(temp)
    config = root / "input.toml"

    def run(text, name, *options):
        """Записывает временный TOML и запускает solver-cli в отдельный каталог."""
        config.write_text(text)
        return subprocess.run([cli, config, "--output-dir", root / name, *options],
                              text=True, capture_output=True)

    # Это интеграционный тест: каждый запуск идёт через main() solver-cli,
    # чтение TOML и полный сеточный расчёт, затем проверяется записанный CSV.
    profiles = set()
    for name in schemes:
        result = run(source.replace('scheme = "godunov"', f'scheme = "{name}"'), name)
        assert result.returncode == 0, result.stderr
        meta = dict(line.split("=", 1) for line in (root/name/"run.txt").read_text().splitlines())
        assert meta["scheme"] == name and meta["status"] == "complete"
        assert meta["representation"] == "cell_averages" and int(meta["snapshots"]) == 2
        assert float(meta["final_time"]) == 0.25
        with (root/name/"solution.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == 400
        for i, row in enumerate(rows):
            assert int(row["cell"]) == i % 200
            assert float(row["time"]) == (0 if i < 200 else 0.25)
            assert all(math.isfinite(float(v)) for v in row.values())
            assert float(row["density"]) > 0 and float(row["pressure"]) > 0
        density = [float(row["density"]) for row in rows[200:]]
        tv = sum(abs(b-a) for a, b in zip(density, density[1:]))
        assert math.isclose(tv, float(meta["tv_numerical"]), abs_tol=1e-13)
        assert math.isclose(tv-float(meta["tv_exact"]), float(meta["tv_plus"]), abs_tol=1e-13)
        assert 0 < float(meta["epsilon_n"]) < 0.02 and "epsilon_n=" in result.stdout
        profiles.add(tuple(row["density"] for row in rows[200:]))
    assert len(profiles) == 3, "scheme selection produced identical Sod profiles"

    for scheme in schemes[1:]:
        text = source.replace('scheme = "godunov"', f'scheme = "{scheme}"')
        for mode in ("conservative", "characteristic"):
            name = scheme + "-" + mode
            result = run(text, name, "--reconstruction", mode)
            assert result.returncode == 0, result.stderr
            meta = dict(line.split("=", 1) for line in (root/name/"run.txt").read_text().splitlines())
            assert meta["reconstruction_variables"] == mode
            assert meta["reconstruction"] == mode + "_linear"
    invalid_mode = run(source, "invalid-reconstruction", "--reconstruction", "unknown")
    assert invalid_mode.returncode != 0 and "Reconstruction must be" in invalid_mode.stderr

    # Отдельно проверяем отказ при неизвестной схеме и при сбое точного потока.
    invalid = run(source.replace('scheme = "godunov"', 'scheme = "unknown"'), "unknown")
    assert invalid.returncode != 0 and all(s in invalid.stderr for s in schemes)
    high_cfl = source.replace("0.45", "1.1").replace("0.25]", "0.00001]")
    assert run(high_cfl, "high-cfl").returncode == 0

    failed = run(source.replace("max_iterations = 100", "max_iterations = 1"), "failed")
    assert failed.returncode != 0
    meta = (root/"failed"/"run.txt").read_text()
    assert "status=failed" in meta and "final_time=0\n" in meta and "face " in meta

    # На четверти периода эталон смещён. Интеграл синуса проверяет средние в ячейках.
    wave = (fixture.parent / "entropy_wave.toml").read_text()
    wave = wave.replace("cells = 200", "cells = 25").replace("t = [0.0, 1.0]", "t = [0.0, 0.25]")
    result = run(wave, "entropy")
    assert result.returncode == 0, result.stderr
    with (root / "entropy" / "solution.csv").open() as stream:
        initial, final = {}, {}
        for row in csv.DictReader(stream):
            assert abs(float(row["velocity"]) - 1) < 1e-12
            assert abs(float(row["pressure"]) - 1) < 1e-12
            layer = initial if float(row["time"]) == 0 else final
            layer[int(row["cell"])] = float(row["density"])

    def mean_density(i, time):
        a, b = 2 * math.pi * (i / 25 - time), 2 * math.pi * ((i + 1) / 25 - time)
        return 1 + 0.2 * (math.cos(a) - math.cos(b)) / (b - a)

    assert max(abs(initial[i] - mean_density(i, 0)) for i in range(25)) < 1e-12
    assert abs(sum(final.values()) - sum(initial.values())) / 25 < 1e-12
    error = sum(abs(final[i] - mean_density(i, .25)) for i in range(25)) / 25
    meta = dict(line.split("=", 1) for line in (root / "entropy" / "run.txt").read_text().splitlines())
    assert math.isclose(float(meta["epsilon_n"]), error, abs_tol=1e-12)
