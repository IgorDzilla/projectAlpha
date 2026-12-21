"""Проверки повторной обработки на выходных файлах make run."""
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import process_results as post
import zachet_table as z


class ProcessingTests(unittest.TestCase):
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
                self.assertEqual(len(z.read_table(z.TABLE)), len(list(z.series())) + 72 + 8)
                linear = results / "linear"
                self.assertEqual(len(list(linear.glob("*.png"))), 4)
                self.assertEqual(len((linear / "orders.csv").read_text().splitlines()), 41)
                out = results / "compare"
                self.assertEqual(len(list(out.glob("*.png"))), 15)
                self.assertEqual((out / "machine.txt").read_bytes(), (raw / "machine.txt").read_bytes())
                for name in ("orders.csv", "sod_widths.csv"):
                    self.assertEqual(len((out / name).read_text().splitlines()), 7)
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
