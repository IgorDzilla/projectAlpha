"""Сеточные проверки Роу. Ключ --export сохраняет таблицы и профили для доклада."""
import argparse
import csv
import math
from pathlib import Path
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from solver_run import config_text, run
from zachet_table import RIEMANN, end_time, problem

FLUXES = ("exact", "roe", "roe_nofix", "hllc")
SIZES = (50, 100, 200, 400, 800)
# Верхние границы L1 для Роу на 100 ячейках, CFL=0.9.
LIMITS = {"sod": .014, "toro1": .013, "toro3": .20, "toro4": .81, "toro5": .064}


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def profile(folder, end, size):
    with (folder / "solution.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if float(r["time"]) == end]
    require(len(rows) == size, f"{folder}: неверный размер слоя")
    require(all(math.isfinite(float(r[k])) and float(r[k]) > 0
                for r in rows for k in ("density", "pressure")), f"{folder}: нефизичный слой")
    return [(float(r["x"]), float(r["density"])) for r in rows]


def check(cli, root):
    errors = {}
    for test in RIEMANN:
        end = end_time(test)
        for n in SIZES if test in ("sod", "toro1") else (100,):
            for flux in FLUXES if n == 100 else ("roe", "roe_nofix"):
                name = f"{test}-{n}-{flux}"
                folder = root / name
                config = config_text(problem(test, flux), n, "godunov", .9)
                meta = run(cli, config, folder)
                require(meta.get("flux") == flux, f"{name}: {meta.get('error', 'неверный поток')}")
                if test == "toro2" and flux in ("roe", "roe_nofix"):
                    # Нельзя считать произвольную ошибку CLI ожидаемым отказом.
                    require(meta["status"] == "failed" and meta["accepted_steps"] == "0"
                            and float(meta["final_time"]) == 0 and meta["snapshots"] == "1"
                            and "cell 49 at t=" in meta["error"]
                            and "p=-" in meta["error"] and "positive finite density/pressure" in meta["error"]
                            and "epsilon_n" not in meta, f"{name}: {meta}")
                    profile(folder, 0, n)
                    errors[test, n, flux] = None
                    continue
                require(meta["status"] == "complete" and float(meta["final_time"]) == end,
                        f"{name}: {meta.get('error', 'не достигнуто конечное время')}")
                profile(folder, end, n)
                error = float(meta["epsilon_n"])  # длина области равна 1
                require(0 < error <= float(meta["linf"]) < math.inf, f"{name}: неверные нормы")
                errors[test, n, flux] = error
                if flux == "roe" and n == 100:
                    require(error < LIMITS[test], f"{name}: L1={error}")
    for n in SIZES:
        require(math.isclose(errors["sod", n, "roe"], errors["sod", n, "roe_nofix"],
                             rel_tol=1e-9), f"Сод: поправка изменила ошибку, N={n}")
        require(errors["toro1", n, "roe"] < errors["toro1", n, "roe_nofix"],
                f"Торо-1: поправка не уменьшила L1, N={n}")
    for test in ("sod", "toro1"):
        for flux in ("roe", "roe_nofix"):
            e = [errors[test, n, flux] for n in SIZES]
            min_reduction = 3 if (test, flux) == ("toro1", "roe_nofix") else 4
            require(all(a > b for a, b in zip(e, e[1:])) and e[0] > min_reduction * e[-1],
                    f"{test} {flux}: нарушена сходимость {e}")
    return errors


def write_csv(path, header, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def export(cli, root, errors, out):
    out.mkdir(parents=True, exist_ok=True)
    write_csv(out / "errors.csv", ("test", "N", "CFL", "t_end", "flux", "status", "L1"),
              ((test, n, .9, end_time(test), flux, "failed" if e is None else "complete", e)
               for (test, n, flux), e in errors.items()))
    for test, n, other in (("sod", 200, "roe_nofix"), ("toro1", 200, "roe_nofix"),
                           ("toro5", 100, "exact")):
        end = end_time(test)
        ref = root / f"{test}-ref"
        meta = run(cli, config_text(problem(test), 4000), ref)
        require(meta["status"] == "complete", f"{test}: нет точного профиля")
        points = profile(ref, end, 4000)
        # Для графика сохраняем оба края разрывов и каждую восьмую точку веера.
        indices = set(range(0, len(points), 8)) | {len(points)-1}
        for i in range(1, len(points)):
            if abs(points[i][1] - points[i-1][1]) > .01:
                indices.update((i-1, i))
        write_csv(out / f"{test}-ref.csv", ("x", "rho"), (points[i] for i in sorted(indices)))
        fixed = profile(root / f"{test}-{n}-roe", end, n)
        comparison = profile(root / f"{test}-{n}-{other}", end, n)
        write_csv(out / f"{test}.csv", ("x", "roe", other),
                  ((x, rho, r[1]) for (x, rho), r in zip(fixed, comparison)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cli", type=Path)
    parser.add_argument("--export", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        data = check(args.cli.resolve(), Path(tmp))
        if args.export:
            export(args.cli.resolve(), Path(tmp), data, args.export)
        print(f"Verified {len(data)} grid runs, including two expected Toro-2 failures")
