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
                  patch.object(z, "run", side_effect=AssertionError("повторный запуск CLI"))):
                shutil.copytree(Path(__file__).parent / "configs", Path(tmp) / "configs")
                post.main()
                self.assertEqual(len(z.read_table(z.TABLE)), len(list(z.series())))
                out = results / "compare"
                self.assertEqual(len(list(out.glob("*.png"))), 15)
                for name in ("orders.csv", "sod_widths.csv"):
                    self.assertEqual(len((out / name).read_text().splitlines()), 7)
                before = {p: p.read_bytes() for p in [z.TABLE, *out.iterdir()]}
                (raw / "godunov/smooth/20/solution.csv").unlink()
                with self.assertRaises(FileNotFoundError):
                    post.main()
                for path, content in before.items():
                    self.assertEqual(path.read_bytes(), content)
