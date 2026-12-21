"""Проверка TOML и выходных файлов на реальном transport-cli."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

cli, configs = sys.argv[1], Path(sys.argv[2])
sine = (configs / "sine.toml").read_text()
composite = (configs / "composite.toml").read_text()


def read(path):
    with path.open() as stream:
        return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]


def check(folder, scheme, n, steps, end):
    meta = dict(line.split("=", 1) for line in (folder / "run.txt").read_text().splitlines())
    assert meta["status"] == "complete" and meta["scheme"] == scheme
    assert int(meta["cells"]) == n and int(meta["accepted_steps"]) == steps
    assert float(meta["final_time"]) == end and float(meta["integration_seconds"]) > 0
    history = read(folder / "history.csv")
    assert len(history) == steps + 1 and history[-1]["time"] == end
    for i, row in enumerate(history):
        assert row["step"] == i and abs(row["mass"] - history[0]["mass"]) < 1e-12
        if i:
            assert row["time"] > history[i-1]["time"]
            assert row["tv_growth"] == row["tv"] - history[i-1]["tv"]
    peak = max(history[1:] or history, key=lambda row: row["tv_growth"])
    assert float(meta["TV_growth"]) == peak["tv_growth"]
    assert int(meta["tv_max_step"]) == peak["step"]
    data = read(folder / "solution.csv")
    assert len(data) == n * (2 if steps else 1)
    final = data[-n:]
    for i, row in enumerate(final):
        assert row["time"] == end and row["cell"] == i
        assert abs(row["x"] - (i+.5)/n) < 1e-14
        assert abs(row["u"] - row["u_exact"]) == row["error"]
    assert math.isclose(sum(row["error"] for row in final)/n, float(meta["L1"]))
    assert max(row["error"] for row in final) == float(meta["Linf"])
    assert math.isclose(sum(abs(row["u"] - final[i-1]["u"]) for i, row in enumerate(final)),
                        history[-1]["tv"])
    return final


with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    path = root / "input.toml"

    def run(config, name, valid=True):
        path.write_text(config)
        result = subprocess.run([cli, path, "--output-dir", root / name], capture_output=True, text=True)
        assert (result.returncode == 0) == valid, (result.stderr, config)

    run(sine, "sine")
    check(root / "sine", "upwind", 20, 40, 1)
    run(composite, "mm")
    mm = check(root / "mm", "tvd_minmod", 100, 1000, 5)
    run(composite.replace("minmod", "mc"), "mc")
    mc = check(root / "mc", "tvd_mc", 100, 1000, 5)
    assert any(abs(a["u"]-b["u"]) > .01 for a, b in zip(mm, mc))
    run(sine, "mm", False)
    assert check(root / "mm", "tvd_minmod", 100, 1000, 5) == mm
    run(sine.replace("t = [0.0, 1.0]", "t = [1, 1]"), "zero")
    check(root / "zero", "upwind", 20, 0, 1)
    run(sine.replace("t = [0.0, 1.0]", "t = [1, 1.125]").replace("speed = 1.0", "speed = 2"), "shift")
    shifted = check(root / "shift", "upwind", 20, 10, 1.125)
    for row in shifted:
        exact = -math.cos(2*math.pi*row["x"])*math.sin(math.pi/20)/(math.pi/20)
        assert abs(row["u_exact"] - exact) < 1e-12
    for old, new in (("speed = 1.0", "speed = -1"), ("periodic", "wall"), ("20", "20.5"),
                     ("20", "1"), ("upwind", "unknown"), ("sine", "bell"), ("0.5", "1.1"),
                     ("0.5", "nan"), ("upwind", "tvd"), ("config_version = 1", "config_version = 2"),
                     ("linear_transport_1d", "other"), ("t = [0.0, 1.0]", "t = [1, 0]"),
                     ("x = [0.0, 1.0]", "x = [0, 2]")):
        run(sine.replace(old, new), "invalid", False)
    run(composite.replace("minmod", "other"), "invalid", False)
    run(sine + 'limiter = "mc"\n', "invalid", False)
    run(sine + 'limter = "mc"\n', "invalid", False)
    assert not (root / "invalid").exists()
