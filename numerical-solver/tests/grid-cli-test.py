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
    for text, key in [(high_cfl, "solver.cfl"),
                      (source.replace("cells =", "oops ="), "grid.oops"),
                      (source.replace("cells = 200", "cells = -1"), "grid.cells")]:
        line = next(i for i, row in enumerate(text.splitlines(), 1)
                    if row.startswith(key.split(".")[1] + " ="))
        bad = run(text, key)
        assert bad.returncode and f"line {line}: {key}" in bad.stderr, bad.stderr
        assert not (root / key).exists()
    assert run(high_cfl.replace("1.1", "1.0"), "limit").returncode == 0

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

    # Зачётный TOML v4, короткие имена и обратная совместимость.
    exam = (fixture.parent / "zachet_sod.toml").read_text()
    for short, full in zip(("gk", "gkr"), schemes[1:]):
        result = run(exam.replace('"gkr"', f'"{short}"'), short)
        assert result.returncode == 0, result.stderr
        meta = dict(line.split("=", 1) for line in (root/short/"run.txt").read_text().splitlines())
        assert meta["scheme"] == full and meta["flux"] == "exact"
    assert "flux=exact" in (root/"godunov"/"run.txt").read_text()

    # Меняем только поток. На Торо-1 трансзвуковое разрежение различает режимы Роу.
    transonic = (fixture.parent / "roe_toro1.toml").read_text()
    for scheme in schemes:
        errors = {}
        for flux in ("exact", "roe", "roe_nofix"):
            text = transonic.replace('"godunov"', f'"{scheme}"').replace('"roe"', f'"{flux}"')
            name = scheme + "-" + flux
            result = run(text, name)
            assert result.returncode == 0, result.stderr
            meta = dict(line.split("=", 1) for line in (root/name/"run.txt").read_text().splitlines())
            assert meta["flux"] == flux and meta["scheme"] == scheme
            assert meta["status"] == "complete" and float(meta["final_time"]) == .2
            cells, steps = int(meta["cells"]), int(meta["accepted_steps"])
            faces = (cells + 1) * steps
            predictor = 2 * cells * steps if scheme == "godunov_kolgan_rodionov" else 0
            assert int(meta["riemann_solves"]) == faces
            assert int(meta["physical_flux_evaluations"]) == predictor + faces * (1 if flux == "exact" else 2)
            assert "operation_counts_match=1" in result.stdout
            errors[flux] = float(meta["epsilon_n"])
        assert len(set(errors.values())) == 3, errors
        if scheme == "godunov":
            assert errors["roe"] < errors["roe_nofix"], errors

    # На сильном разрежении чистый Роу теряет положительность. CLI сохраняет
    # последний допустимый слой и не выдаёт прерванный расчёт за успешный.
    expansion = transonic.replace('"toro1"', '"toro2"').replace("0.2]", "0.15]")
    failed = run(expansion, "roe-expansion")
    assert failed.returncode != 0 and "cell " in failed.stderr, failed.stderr
    meta = dict(line.split("=", 1) for line in (root/"roe-expansion"/"run.txt").read_text().splitlines())
    assert meta["status"] == "failed" and meta["flux"] == "roe"
    with (root/"roe-expansion"/"solution.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert float(rows[-1]["time"]) == float(meta["final_time"]) < .15
    assert all(float(row["density"]) > 0 and float(row["pressure"]) > 0 for row in rows)

    # Один и тот же сеточный расчёт с выбором каждого потока из TOML.
    sod_profiles = {}
    for flux in ("exact", "roe", "roe_nofix", "osher", "hll", "hllc"):
        name = "sod-flux-" + flux
        result = run(source.replace("[solver]", f'[solver]\nflux = "{flux}"'), name)
        assert result.returncode == 0, (flux, result.stderr)
        meta = dict(line.split("=", 1) for line in (root/name/"run.txt").read_text().splitlines())
        assert meta["flux"] == flux and meta["status"] == "complete", meta
        steps, cells = int(meta["accepted_steps"]), int(meta["cells"])
        faces = (cells + 1) * steps
        assert int(meta["riemann_solves"]) == faces > 0
        actual = int(meta["physical_flux_evaluations"])
        expected = meta["expected_physical_flux_evaluations"]
        if flux in ("osher", "hll"):
            assert expected == "variable" and actual >= faces, meta
            if flux == "hll":
                assert actual <= 2 * faces, meta
        else:
            assert actual == int(expected) == faces * (1 if flux in ("exact", "hllc") else 2), meta
        assert "operation_counts_match=1" in result.stdout
        sod_profiles[flux] = (root/name/"solution.csv").read_bytes()
    assert len({sod_profiles[flux] for flux in ("exact", "roe", "osher", "hll", "hllc")}) == 5

    def reject(original, replacement, field, anchor=None):
        assert original in exam
        text = exam.replace(original, replacement, 1)
        line = text[:text.index(anchor or replacement)].count("\n") + 1
        result = run(text, "rejected")
        assert result.returncode != 0 and not (root/"rejected").exists()
        assert f"line {line}:" in result.stderr and field in result.stderr, result.stderr

    reject('flux = "exact"', 'flux = "unknown_flux"', "solver.flux")
    reject('flux = "exact"', 'flux = 42', "solver.flux")
    reject('flux = "exact"', 'fluz = "exact"', "solver.fluz")
    reject('scheme = "gkr"', '', "solver.scheme", "[solver]")
    reject('scheme = "gkr"', 'scheme = "oops"', "solver.scheme")
    reject('type = "sod"', 'type = "unknown"', "initials.type")
    reject("cells = 200", "cells = 0", "grid.cells")
    reject("gamma = 1.4", "gamma = 1.0", "parameters.gamma")
    reject("cfl = 0.8", "cfl = nan", "solver.cfl")
    reject("t = [0.0, 0.2]", "t = [0.0, -1.0]", "domain.t")
    reject('type = "transmissive"', 'type = "bad"', "boundaries.left.type")

    # §23.20. Давление промежуточного состояния может быть отрицательным
    # даже при положительном давлении на всех принятых слоях.
    mc = exam.replace('scheme = "gkr"', 'scheme = "maccormack"').replace(
        'flux = "exact"', 'flux = "none"\nkappa = 0\nalternate = true')
    result = run(mc, "mc-alt", "--history")
    assert result.returncode == 0, result.stderr
    with (root/"mc-alt/history.csv").open() as stream:
        history = list(csv.DictReader(stream))
    assert history[0]["min_predictor_pressure"] == ""
    assert next(int(r["step"]) for r in history[1:] if float(r["min_predictor_pressure"]) < 0) == 9
    assert min(float(r["min_pressure"]) for r in history) > 0
    assert math.isclose(float(history[-1]["time"]), .2)
    result = run(mc.replace("cfl = 0.8", "cfl = 0.6"), "mc-negative")
    assert result.returncode != 0 and "p=-" in result.stderr, result.stderr
    assert "accepted_steps=6\n" in (root/"mc-negative/run.txt").read_text()

    toro = mc.replace('"sod"', '"toro2"').replace("0.2]", "0.15]").replace(
        "kappa = 0\nalternate = true", "kappa = 1")
    assert run(toro.replace("cfl = 0.8", "cfl = 0.201723"), "mc-low").returncode == 0
    result = run(toro.replace("cfl = 0.8", "cfl = 0.201724"), "mc-high")
    assert result.returncode != 0 and "p=-" in result.stderr, result.stderr
    assert "accepted_steps=0\n" in (root/"mc-high/run.txt").read_text()
