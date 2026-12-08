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

    def run(text, name):
        config.write_text(text)
        return subprocess.run([cli, config, "--output-dir", root / name],
                              text=True, capture_output=True)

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

    invalid = run(source.replace('scheme = "godunov"', 'scheme = "unknown"'), "unknown")
    assert invalid.returncode != 0 and all(s in invalid.stderr for s in schemes)
    high_cfl = source.replace("0.45", "1.1").replace("0.25]", "0.00001]")
    assert run(high_cfl, "high-cfl").returncode == 0

    failed = run(source.replace("max_iterations = 100", "max_iterations = 1"), "failed")
    assert failed.returncode != 0
    meta = (root/"failed"/"run.txt").read_text()
    assert "status=failed" in meta and "final_time=0\n" in meta and "face " in meta
