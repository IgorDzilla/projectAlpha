"""15.5. Разрежение Торо-1 и отказ первого шага Торо-2."""
import csv
import os
from pathlib import Path
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import timing
import zachet_table as z


def demonstrate(root, out):
    fig, ax = plt.subplots(figsize=(8, 4.5), layout="constrained")
    data = []
    cli = z.ROOT / "build/solver-cli"
    for flux, label in (("roe", "С поправкой"), ("roe_nofix", "Без поправки")):
        folder = root / flux
        cfg = z.config_text(z.problem("toro1", flux), 100, "godunov", .9)
        meta = z.run(cli, cfg, folder, env={**os.environ, **timing.LIMITS})
        if meta.get("status") != "complete" or float(meta["final_time"]) != .2:
            raise RuntimeError(meta)
        timing.validate_run(meta, folder)
        with (folder / "solution.csv").open() as stream:
            layer = [r for r in csv.DictReader(stream) if float(r["time"]) == .2]
        rho = [float(r["density"]) for r in layer]
        jump = rho[29] - rho[30]
        ax.plot([float(r["x"]) for r in layer], rho, "o-", ms=4, label=f"{label}, Δρ = {jump:.3f}")
        data.append(dict(test="toro1", flux=flux, jump=jump, L1=meta["epsilon_n"],
                         steps=meta["accepted_steps"], error=""))
    if data[1]["jump"] <= data[0]["jump"] or float(data[1]["L1"]) <= float(data[0]["L1"]):
        raise ValueError("Скачок разрежения не воспроизведён")
    ax.set(xlim=(.215, .395), ylim=(.53, 1), xlabel="x", ylabel="Плотность ρ",
           title="Торо-1  ·  Скачок внутри волны разрежения при x = 0,3")
    ax.grid(alpha=.2)
    ax.legend()
    failure = z.run(cli, z.config_text(z.problem("toro2", "roe_nofix"), 100, "godunov", .9),
                    root / "toro2", env={**os.environ, **timing.LIMITS})
    if not (failure.get("flux") == "roe_nofix" and failure.get("status") == "failed"
            and failure["accepted_steps"] == "0" and float(failure["final_time"]) == 0
            and "cell 49 at t=" in failure["error"] and "p=-" in failure["error"]):
        raise RuntimeError(failure)
    data.append(dict(test="toro2", flux="roe_nofix", jump="", L1="", steps=0, error=failure["error"]))
    fig.savefig(out / "roe_rarefaction.png", dpi=180)
    plt.close(fig)
    z.cross.write_csv(out / "roe_demo.csv", data)
    return dict(scheme="godunov", flux="roe_nofix", test="toro1", N=100, CFL=.9,
                t_end=.2, L1=meta["epsilon_n"], Linf=meta["linf"],
                cpu_s=meta["integration_seconds"], steps=meta["accepted_steps"], TV_growth="")


if __name__ == "__main__":
    out = z.TABLE.parent / "compare"
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        row = demonstrate(Path(tmp), out)
    z.update(z.TABLE, [row], append=True)
