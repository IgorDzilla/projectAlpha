"""Проверки повторной обработки на выходных файлах make run."""
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import process_results as post
import zachet_table as z


class ProcessingTests(unittest.TestCase):
    def test_failed_rerun_removes_stale_success(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = Path(tmp) / "table.csv"
            case = dict(scheme="godunov", flux="roe", test="toro2", N=100, CFL=.9,
                        t_end=.15, L1=.01, Linf=.1, cpu_s=.01, steps=10, TV_growth="")
            other = dict(case, flux="exact")
            z.update(table, [case, other])
            z.update(table, [other], [dict(case, cpu_s=.002)])
            rows = {key[1]: row for key, row in z.read_table(table).items()}
            self.assertEqual(rows["exact"]["cpu_s"], "0.01")
            self.assertEqual([rows["roe"][field] for field in ("L1", "Linf", "cpu_s", "steps")],
                             ["", "", "0.002", "0"])
            z.update(table, [case])
            self.assertEqual(next(row for key, row in z.read_table(table).items()
                                  if key[1] == "roe")["cpu_s"], "0.01")

    def test_seven_scheme_plan(self):
        cases = list(z.comparison_series(z.CATALOG))
        self.assertEqual(len(cases), 7 * 19)
        rows = {(s, t, n): (c, f) for s, _, t, n, c, f in cases}
        self.assertEqual(len(rows), len(cases))
        for n in z.SIZES["smooth"]:
            cfl, flux = rows["weno5", "smooth", n]
            self.assertAlmostEqual(cfl / n, .4 * (1/n)**(5/3))
            self.assertEqual(flux, "hllc")
        self.assertEqual(rows["weno5", "toro2", 100], (.2, "hllc"))
        self.assertEqual(rows["eno3", "sod", 200], (.4, "hllc"))
        self.assertEqual(rows["maccormack", "toro2", 100], (.2, "none"))
        self.assertEqual(rows["maccormack", "toro3", 200], (.4, "none"))
        self.assertEqual(rows["maccormack", "sod", 800], (.8, "none"))
        self.assertEqual(z.gas_folder("maccormack", "sod", 200, "none"), z.RAW / "maccormack/sod/200")
        for r in z.coverage(rows):
            self.assertEqual((r["smooth"], r["sod_200"], r["toro_100_200"],
                              r["sod_grids"], r["work_precision_curves"]), (4, 1, 10, 5, 2))
        del rows["eno3", "sod", 200]
        eno = next(r for r in z.coverage(rows) if r["scheme"] == "eno3")
        self.assertEqual((eno["sod_200"], eno["sod_grids"], eno["work_precision_curves"]), (0, 4, 1))

    def test_plot_seven_curves(self):
        # Условные значения проверяют только построение графика в памяти.
        rows = {(s, t, n): dict(N=n, cpu_s=n/1000, L1=1/n)
                for s, _, t, n, _, _ in z.comparison_series(z.CATALOG)}
        with patch.object(z, "METHODS", tuple(z.CATALOG)), patch.object(post, "save") as save:
            for test in ("smooth", "sod"):
                for time_axis in (False, True):
                    orders = post.comparison(Path("."), rows, test, time_axis)
                    fig = save.call_args.args[0]
                    try:
                        self.assertEqual(len(fig.axes[0].lines), 7)
                        self.assertTrue(all(abs(o["mean_order"] - 1) < 1e-12 for o in orders))
                    finally:
                        post.plt.close(fig)

    def test_interrupted_run(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(z, "RAW", Path(tmp)):
            (z.RAW / ".incomplete").touch()
            with self.assertRaisesRegex(ValueError, "прервана"):
                list(z.collect())

    @unittest.skipUnless((z.RAW / "exact/sod/run.txt").exists(), "сначала выполните make run")
    def test_offline(self):
        with tempfile.TemporaryDirectory() as tmp:
            results = Path(tmp) / "results"
            raw = results / "zachet"
            shutil.copytree(z.RAW, raw)
            with (patch.object(z, "ROOT", Path(tmp)), patch.object(z, "RAW", raw),
                  patch.object(z, "TABLE", results / "table.csv"),
                  patch.object(z.cross, "run", side_effect=AssertionError("повторный запуск cross-cli")),
                  patch.object(z, "run", side_effect=AssertionError("повторный запуск CLI"))):
                shutil.copytree(Path(__file__).parent / "configs", Path(tmp) / "configs")
                post.main()
                failed = int(z.timing.read_machine(raw / "machine.txt")["gas_failures"])
                self.assertEqual(len(z.read_table(z.TABLE)), len(list(z.series())) + 72 + 8)
                linear = results / "linear"
                self.assertEqual(len(list(linear.glob("*.png"))), 4)
                self.assertEqual(len((linear / "orders.csv").read_text().splitlines()), 41)
                out = results / "compare"
                self.assertEqual(len(list(out.glob("*.png"))), 16)
                comparison = z.read_table(out / "riemann.csv")
                self.assertEqual(len(comparison), len(z.FLUXES)*len(z.RIEMANN)-failed)
                self.assertEqual({k[2] for k in comparison if k[1] == "roe"}, set(z.RIEMANN) - {"toro2"})
                self.assertIn("godunov,roe,toro2,100", (out / "riemann_failures.csv").read_text())
                failure = raw / "godunov/roe/toro2/100/run.txt"
                original = failure.read_text()
                failure.write_text(original.replace("cell 49", "cell 48"))
                with self.assertRaises(ValueError):
                    post.main()
                failure.write_text(original)
                self.assertEqual((out / "machine.txt").read_bytes(), (raw / "machine.txt").read_bytes())
                for name in ("orders.csv", "sod_widths.csv"):
                    self.assertEqual(len((out / name).read_text().splitlines()), 1 + 2 * len(z.METHODS))
                cross = results / "cross"
                self.assertEqual(len(z.read_table(cross / "table.csv")), 8)
                self.assertEqual(len((cross / "energy_balance.csv").read_text().splitlines()), 25)
                for file in ("energy_balance.png", "sod_profiles.png", "toro3_profiles.png"):
                    self.assertTrue((cross / file).is_file())
                before = {p: p.read_bytes() for p in [z.TABLE, *out.iterdir(), *linear.iterdir(), *cross.iterdir()]}
                for path in (raw / "linear/upwind/sine/20/run.txt",
                             next((raw / "cross/raw/sod/q2").glob("*/weighted/timing.txt"))):
                    original = path.read_text()
                    path.write_text(original.replace("threads_after=", "threads_after=9"))
                    with self.assertRaisesRegex(ValueError, "поток"):
                        post.main()
                    path.write_text(original)
                machine = raw / "machine.txt"
                original = machine.read_text()
                machine.write_text(original.replace("cross_runs=24", "cross_runs=23"))
                with self.assertRaisesRegex(ValueError, "состав серии"):
                    post.main()
                machine.write_text(original)
                next((raw / "cross/raw/toro3/q12").glob("*/total/summary.csv")).unlink()
                with self.assertRaises(FileNotFoundError):
                    post.main()
                (raw / "godunov/smooth/20/solution.csv").unlink()
                with self.assertRaises(FileNotFoundError):
                    post.main()
                for path, content in before.items():
                    self.assertEqual(path.read_bytes(), content)

    @unittest.skipUnless((z.RAW / "linear/upwind/sine/20/run.txt").exists(), "сначала выполните make transport")
    def test_linear(self):
        raw = z.RAW / "linear"
        rows = list(z.linear.collect(raw))
        self.assertEqual(len(list(z.linear.series())), 56)
        self.assertEqual(len(rows), 72)
        self.assertEqual(sum(r["test"] == "lin_sine" for r in rows), 40)
        for scheme in z.linear.SCHEMES:
            for n in z.linear.COMPOSITE:
                pair = [r for r in rows if r["scheme"] == scheme and r["N"] == n]
                self.assertEqual([r["test"] for r in pair], ["adv_step", "adv_sin2"])
                meta = (raw / scheme / "composite" / str(n) / "run.txt").read_text()
                report = dict(line.split("=", 1) for line in meta.splitlines())
                self.assertAlmostEqual(sum(r["L1"] for r in pair), float(report["L1"]))
                self.assertEqual(max(r["Linf"] for r in pair), float(report["Linf"]))
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "upwind/sine"
            shutil.copytree(raw / "upwind/sine", folder)
            history = folder / "20/history.csv"
            lines = history.read_text().splitlines()
            lines[2] = "1,3,0,0,0"
            history.write_text("\n".join(lines))
            with self.assertRaisesRegex(ValueError, "история"):
                next(z.linear.collect(Path(tmp)))
