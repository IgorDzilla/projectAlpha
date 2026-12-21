"""Проверка TOML, двухмерных срезов и остановки расчёта каверны."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile


cli, template = sys.argv[1:]
base = Path(template).read_text().replace("nx = 33", "nx = 9").replace("ny = 33", "ny = 7")
base = base.replace("t_end = 30.0", "t_end = 0.02").replace("save_every = 0", "save_every = 3")


def run(folder, text, success):
    config = folder.with_suffix(".toml")
    config.write_text(text)
    result = subprocess.run([cli, config, "--output-dir", folder], capture_output=True, text=True)
    assert (result.returncode == 0) == success, result.stdout + result.stderr


with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    out = root / "ok"
    run(out, base, True)
    meta = dict(line.split("=", 1) for line in (out / "run.txt").read_text().splitlines())
    assert meta["stop"] == "t_end" and float(meta["final_time"]) == .02
    assert (out / "step_3.csv").is_file()
    before = (out / "solution.csv").read_text()
    rows = list(csv.DictReader(before.splitlines()))
    assert len(rows) == 63 and float(rows[1]["x"]) == .125 and float(rows[9]["y"]) == 1/6
    assert all(float(row["pressure"]) == 400*float(row["density"]) for row in rows)
    run(out, base, False)
    assert (out / "solution.csv").read_text() == before
    for key, value in [("nx = 9", "nx = 3"), ("mach = 0.05", "mach = 0"),
                       ("alternate = true", "alternate = 1"), ("cfl = 0.4", "cfl = nan")]:
        run(root / "bad", base.replace(key, value), False)
        assert not (root / "bad").exists()
    run(root / "limit", base.replace("max_steps = 2000000", "max_steps = 1"), False)
    assert "status=failed" in (root / "limit/run.txt").read_text()
    assert (root / "limit/last_valid.csv").is_file()
    run(root / "steady", base.replace("lid_velocity = 1.0", "lid_velocity = 0")
        .replace("t_end = 0.02", "t_end = 2").replace("save_every = 3", "save_every = 0"), True)
    assert "stop=steady" in (root / "steady/run.txt").read_text()
