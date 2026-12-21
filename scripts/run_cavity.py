"""Серия §23.18. Каждый расчёт получает свой TOML и пустой каталог."""
import argparse
import concurrent.futures
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]


def calculate(case, base, cli):
    n, re = case
    folder = base / f"re{re}_n{n}"
    config = folder.with_suffix(".toml")
    with config.open("x") as stream:
        stream.write(f"""[grid]
nx = {n}
ny = {n}
[problem]
reynolds = {re}
mach = 0.05
lid_velocity = 1.0
initial_density = 1.0
[solver]
cfl = 0.4
alternate = true
t_end = 60.0
tolerance = 1e-5
max_steps = 2000000
[output]
directory = "{folder.name}"
save_every = 0
""")
    subprocess.run([cli, config], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cli", type=Path, default=ROOT / "build/cavity-cli")
    parser.add_argument("--output", type=Path, default=ROOT / "results/cavity-series")
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    cases = [(n, re) for n in (33, 65, 129) for re in (1000, 400, 100, 20)]
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(lambda case: calculate(case, args.output, args.cli), cases))
