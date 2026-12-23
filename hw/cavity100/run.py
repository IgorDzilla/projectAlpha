"""Расчёт девяти вариантов каверны из корня проекта."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = ROOT / 'results/cavity100'
CFL = (0.2, 0.4, 0.6)
GRIDS = (33, 65, 129)


def case(c, n):
    return OUT / f'cfl{round(c*10)}_n{n}'


def run(pair):
    c, n = pair
    folder = case(c, n)
    config = folder.with_suffix('.toml')
    settings = f"""[grid]
nx = {n}
ny = {n}
[problem]
reynolds = 100
mach = 0.05
lid_velocity = 1.0
initial_density = 1.0
[solver]
cfl = {c}
alternate = true
t_end = 60.0
tolerance = 1e-5
max_steps = 2000000
[output]
directory = "{folder.name}"
save_every = 0
"""
    if config.exists() and config.read_text() != settings:
        raise ValueError(f'Настройки {config} отличаются от параметров серии')
    if not folder.exists():
        config.write_text(settings)
        subprocess.run([ROOT/'build/cavity-cli', config], check=True)
    meta = dict(line.split('=') for line in (folder/'run.txt').read_text().splitlines())
    if meta.get('status') != 'complete' or meta.get('stop') != 'steady':
        raise RuntimeError(f'{folder} — стационар не подтверждён')


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(run, [(c, n) for n in reversed(GRIDS) for c in CFL]))
