"""Integration checks with the two section 3 fixtures. No plotting dependencies."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def read(path):
    with path.open(encoding="utf-8") as file:
        return list(csv.DictReader(file))


cli, configs = map(Path, sys.argv[1:])
with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    config = root / "case.toml"

    def run(text, directory):
        config.write_text(text, encoding="utf-8")
        return subprocess.run([cli, config, "--output-dir", directory],
                              capture_output=True, text=True)

    for name, end in (("sod", 0.2), ("toro3", 0.012)):
        source = (configs / (name + ".toml")).read_text(encoding="utf-8")
        for form in ("internal", "total", "weighted"):
            out = root / name / form
            result = run(source.replace('"internal"', f'"{form}"'), out)
            assert result.returncode == 0, result.stderr
            row, = read(out / "summary.csv")
            assert row["energy_form"] == form and row["status"] == "ok"
            assert float(row["t"]) == end and int(row["steps"]) > 0
            assert float(row["cpu_s"]) > 0
            assert len(read(out / "nodes.csv")) == 201
            assert len(read(out / "cells.csv")) == 200
            diag = read(out / "diagnostics.csv")
            assert len(diag) == int(row["steps"]) + 1
            assert all(float(r[k]) > 0 for r in diag for k in ("min_v", "min_p", "min_rho"))
            assert max(abs(float(r["momentum_residual"])) for r in diag) < 1e-10
            if form != "internal":
                assert float(row["max_energy_error"]) < 1e-10
            profile = read(out / "profile.csv")
            assert len(profile) == 200
            errors = [abs(float(r["rho"]) - float(r["rho_exact"])) for r in profile]
            assert math.isclose(sum(errors)/200, float(row["L1"]), abs_tol=1e-14)
            assert max(errors) == float(row["Linf"]) and float(row["L1"]) < 0.05

    for bad in (source.replace("nu1 = 0.3", "nu1 = -0.3"),
                source.replace("nu2 = 2.0", "nu2 = nan"),
                source.replace("internal", "unknown"),
                source.replace("cells = 200", "cells = 201"),
                source.replace("cfl = 0.05", "cfl = 0"),
                source.replace("pressure = 0.01", "pressure = -1"),
                source.replace("nu2 =", "typo =")):
        assert run(bad, root / "invalid").returncode != 0

    # A rejected step must not turn a partial result into a successful test.
    failed = root / "failed"
    unstable = source.replace("nu1 = 0.3", "nu1 = 0").replace("nu2 = 2.0", "nu2 = 0")
    result = run(unstable.replace("cfl = 0.05", "cfl = 0.4"), failed)
    assert result.returncode != 0
    row, = read(failed / "summary.csv")
    assert row["status"] == "failed" and row["reason"]
    assert 0 < float(row["t"]) < float(row["t_end"])
    assert read(failed / "diagnostics.csv")[-1]["t"] == row["t"]
    assert len(read(failed / "profile.csv")) == 200
