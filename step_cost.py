"""Пункт 13.2. Один прогрев и пять измерений на одной сборке Release."""
import os
import platform
from pathlib import Path
from statistics import median
import tempfile

import timing
import zachet_table as z

BUILD = z.ROOT / "build"
REPEATS = 5


def cases():
    for scheme, method in z.CATALOG.items():
        for flux in (("none",) if scheme == "maccormack" else (*z.FLUXES, "roe_nofix")):
            yield scheme, flux, "sod", 200, .4, z.config_text(z.problem("sod", flux), 200, method.internal, .4)
    for scheme in z.linear.SCHEMES:
        yield scheme, "none", "lin_sine", 320, z.linear.CFL, z.linear.config_text(scheme, "sine", 320)
    for mode in z.cross.VISCOSITY:
        yield "cross_" + mode, "none", "sod", 200, .2, None


def measure(scheme, flux, test, n, cfl, config):
    samples = []
    with tempfile.TemporaryDirectory() as tmp:
        for i in range(REPEATS + 1):
            folder = Path(tmp) / str(i)
            if config is None:
                row = z.cross.run(BUILD / "cross-cli", folder, test, "internal", scheme[6:], cfl)
                if row["status"] != "ok":
                    raise RuntimeError(row)
                seconds, steps = float(row["cpu_s"]), int(row["steps"])
                info = (folder / "timing.txt").read_text().splitlines()
                compiler = dict(line.split("=", 1) for line in info)["compiler"]
            else:
                cli = "transport-cli" if test == "lin_sine" else "solver-cli"
                meta = z.run(BUILD / cli, config, folder, env={**os.environ, **timing.LIMITS})
                if meta.get("status") != "complete" or meta.get("error"):
                    raise RuntimeError((scheme, flux, meta.get("error")))
                timing.validate_run(meta, folder)
                seconds, steps = float(meta["integration_seconds"]), int(meta["accepted_steps"])
                compiler = meta["compiler"]
            if not i:
                expected = steps
            elif steps != expected:
                raise ValueError(f"{scheme} {flux}: изменилось число шагов")
            else:
                samples.append(seconds)
    return dict(scheme=scheme, flux=flux, test=test, N=n, CFL=cfl, steps=steps,
                median_s=median(samples), ns_cell_step=round(1e9 * median(samples) / (steps*n), 3),
                min_s=min(samples), max_s=max(samples), repeats=REPEATS, compiler=compiler, architecture=platform.machine())


if __name__ == "__main__":
    rows = [measure(*case) for case in cases()]
    path = z.TABLE.parent / "compare/step_cost.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    z.cross.write_csv(path, rows)
    print(f"{path}: {len(rows)} сочетаний")
