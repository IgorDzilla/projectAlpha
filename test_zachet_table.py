import csv
import json
import subprocess
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import zachet_table as table


class TableTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / "table.csv"
        self.row = dict(zip(table.FIELDS, ("gkr", "exact", "sod", 200, .8, .2, .01, .1, .02, 50, "")))

    def write(self, *rows):
        with self.path.open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=table.FIELDS)
            writer.writeheader()
            writer.writerows(rows)

    def test_invalid(self):
        for key, value in (("L1", "nan"), ("Linf", -1), ("N", 0), ("steps", 1.5),
                           ("cpu_s", 0), ("flux", "unknown"), ("CFL", "inf"),
                           ("test", "lin_sine")):
            with self.subTest(key=key):
                self.write({**self.row, key: value})
                with self.assertRaises(ValueError):
                    table.read_table(self.path)

    def test_missing_and_duplicate(self):
        self.write(self.row)
        with self.assertRaisesRegex(ValueError, "Пропущен"):
            table.check_current(table.read_table(self.path))
        self.write(self.row, dict(self.row, CFL="0.80"))
        with self.assertRaisesRegex(ValueError, "повтор"):
            table.read_table(self.path)

    def test_optional_row_preserves_priority(self):
        self.write(self.row)
        extra = dict(self.row, scheme="godunov", test="toro1", flux="roe_nofix")
        for steps in (51, 52):
            table.update(self.path, [dict(extra, steps=steps)], append=True)
        rows = list(table.read_table(self.path).values())
        self.assertEqual([(r["flux"], r["steps"]) for r in rows], [("exact", "50"), ("roe_nofix", "52")])

    def test_preserve_other_runs(self):
        self.write(self.row, dict(self.row, flux="hllc"))
        with patch.object(table, "collect", return_value=[dict(self.row, steps=51)]):
            table.update(self.path)
            table.update(self.path)
        self.assertEqual({r["flux"]: r["steps"] for r in table.read_table(self.path).values()},
                         {"exact": "51", "hllc": "50"})
        original = self.path.read_bytes()
        with patch.object(table, "collect", return_value=[dict(self.row, cpu_s=0)]):
            with self.assertRaises(ValueError):
                table.update(self.path)
        self.assertEqual(self.path.read_bytes(), original)


@unittest.skipUnless((table.ROOT / "build/solver-cli").exists(), "сначала выполните make build")
class NamedProblems(unittest.TestCase):
    def test_profiles_match_explicit_inputs(self):
        # Сравниваем встроенные начальные данные с отдельным описанием серий.
        with tempfile.TemporaryDirectory() as tmp:
            for test in table.SIZES:
                with self.subTest(test=test):
                    data = table.problem(test)
                    profiles = []
                    for mode in ("explicit", "named"):
                        if mode == "named":
                            data["initials"] = {"type": test}
                        folder = Path(tmp) / test / mode
                        text = table.config_text(data, 100, "godunov", .4)
                        self.assertIn('flux = "exact"', text)
                        table.calculate_case(folder, text)
                        profiles.append((folder / "solution.csv").read_bytes())
                    self.assertEqual(*profiles)


class TimingTests(unittest.TestCase):
    def test_cluster_failure_log(self):
        proc = subprocess.CompletedProcess(["solver-cli"], 1, "warning", "error\nline 2")
        with patch.dict("os.environ", ALPHA_RUN_LOG="1", SLURM_JOB_ID="123"), patch("builtins.print") as log:
            table.timing.log_run("case", proc, {"accepted_steps": "0", "integration_seconds": ".01"}, .3)
        row = json.loads(log.call_args.args[0].removeprefix("ALPHA_RUN "))
        self.assertEqual((row["job"], row["exit_code"], row["steps"], row["integration_s"]), ("123", 1, 0, .01))
        self.assertEqual((row["stdout"], row["stderr"]), (proc.stdout, proc.stderr))

    def test_reject_invalid_measurements(self):
        valid = dict(build_type="Release", compiler="GNU", threads_before="1",
                     threads_after="1", integration_seconds="0.01", timing_includes_history="0")
        table.timing.validate_run(valid, "case")
        for key, value in (("build_type", "Debug"), ("threads_after", "2"),
                           ("threads_before", "0"), ("timing_includes_history", "1"),
                           ("integration_seconds", "nan"), ("integration_seconds", "0")):
            with self.subTest(key=key), self.assertRaises(ValueError):
                table.timing.validate_run({**valid, key: value}, "case")

    def test_missing_machine(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(ValueError, "machine.txt"):
                table.timing.read_machine(Path(tmp) / "machine.txt")
