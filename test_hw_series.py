"""Реестр раздела 7 против правил автопроверки и сборка cost.png на условных данных."""
import tempfile
import tomllib
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

import check_zachet as rules
import hw_series as hw
import hw_plan as plan
import plot_hw
import zachet_table as z


def planned():
    """Все строки table.csv после подключения семи схем и выполнения ДЗ."""
    keys = set(hw.shared())
    keys |= {("godunov", f, t, 100, z.CATALOG["godunov"].cfl, plan.END[t])
             for f in ("exact", "roe", "osher", "hll", "hllc") for t in z.RIEMANN}
    for scheme, profile, n in z.linear.series():
        for test in z.linear.TESTS[profile]:
            keys.add((scheme, "none", test, n, z.linear.CFL, z.linear.END[profile]))
    keys |= {r.key for r in hw.registry() if r.table}
    return [dict(zip(("scheme", "flux", "test", "n", "cfl", "t_end"), map(str, k)), l1="1", linf="1",
                 tv_growth="0") for k in keys]


class RegistryTests(unittest.TestCase):
    def test_keys_unique(self):
        runs = list(hw.registry())
        table = Counter(r.key for r in runs if r.table)
        self.assertFalse([k for k, c in table.items() if c > 1])
        aux = Counter((r.key, r.options) for r in runs if not r.table)
        self.assertFalse([k for k, c in aux.items() if c > 1])

    def test_rules_select_one_row(self):
        rows = planned()
        for item, rule in rules.RULES.items():
            for check in (rule or {}).get("checks", []):
                if check["type"] not in ("order", "value"):
                    continue
                with self.subTest(item=item, where=check["where"]):
                    data = rules.select(rows, check["where"])
                    if check["type"] == "value":
                        self.assertEqual(len(data), 1)
                    else:
                        sizes = [r["n"] for r in data]
                        self.assertGreaterEqual(len(sizes), 2)
                        self.assertEqual(len(sizes), len(set(sizes)), "повтор N ломает порядок")

    def test_section7_rows_planned(self):
        rows = planned()
        for item in hw.REPORTS.values():
            for check in rules.RULES[item]["checks"]:
                with self.subTest(item=item, where=check["where"]):
                    self.assertTrue(rules.select(rows, check["where"]))

    def test_gas_config(self):
        run = next(r for r in hw.registry() if r.options == (("kappa", 0), ("alternate", True)))
        data = tomllib.loads(hw.gas_config(run))
        self.assertEqual(data["solver"]["scheme"], "maccormack")
        self.assertEqual((data["solver"]["kappa"], data["solver"]["alternate"]), (0, True))
        self.assertEqual(data["solver"]["flux"], "none")
        self.assertEqual(data["grid"]["cells"], 200)
        self.assertNotIn("kappa", data["solver"].get("exact", {}))
        eno = next(r for r in hw.registry() if r.scheme == "eno3" and r.options)
        self.assertEqual(tomllib.loads(hw.gas_config(eno))["solver"]["reconstruction_variables"], "conservative")

    def test_missing_or_changed_run_stops_collection(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "case"
            with self.assertRaises(FileNotFoundError):
                hw.checked_run(folder, "expected")
            z.toml(folder).write_text("old")
            with self.assertRaisesRegex(ValueError, "параметры"):
                hw.checked_run(folder, "expected")

    def test_unrelated_failure_is_fatal(self):
        probe = next(r for r in hw.registry() if r.may_fail)
        with tempfile.TemporaryDirectory() as tmp, patch.object(z, "RAW", Path(tmp)), \
                patch.object(hw, "hw_gas", return_value=[probe]), \
                patch.object(z, "calculate_case", side_effect=ValueError("bad config")), \
                self.assertRaisesRegex(ValueError, "bad config"):
            hw.run_gas(["maccormack"])

    def test_expected_failure_kept(self):
        run = next(r for r in hw.registry() if r.may_fail)
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(z, "RAW", Path(tmp) / "raw"), patch.object(hw, "HW", Path(tmp) / "hw"), \
                patch.object(hw, "hw_gas", return_value=[run]), patch.object(hw, "hw_transport", return_value={}), \
                patch.object(z, "calculate_case", side_effect=ValueError("positive finite density/pressure")):
            hw.run_gas(["maccormack"])
            hw.collect_gas(["maccormack"])
            row = hw.read_rows(Path(tmp) / "hw/maccormack/extra.csv")[0]
        self.assertEqual((row["error"], row["l1"], row["options"]), ("positive finite density/pressure", "", hw.extras(run)))
        strict = next(r for r in hw.registry() if not r.may_fail and r.test in hw.GAS)
        with patch.object(hw, "hw_gas", return_value=[strict]), \
                patch.object(z, "calculate_case", side_effect=ValueError("crash")), \
                self.assertRaisesRegex(ValueError, "crash"):
            hw.run_gas(["maccormack"])

    def test_hw_runs_skip_section6(self):
        own = hw.hw_gas(list(hw.REPORTS))
        self.assertFalse({r.key for r in own if r.table} & hw.shared())
        self.assertIn(("maccormack_k0", "none", "sod", 200, .8, .2), {r.key for r in own})
        self.assertEqual(len({hw.hw_folder(r) for r in own}), len(own))


class OutputTests(unittest.TestCase):
    def test_equal_time_uses_log_scale_without_extrapolation(self):
        from hw_maccormack import interpolate
        points = [(1., 1.), (4., .25), (16., .125)]
        self.assertAlmostEqual(interpolate(points, 2.), .5)
        self.assertAlmostEqual(interpolate(points, 8.), .25 / 2**.5)
        for t, error in points:
            self.assertAlmostEqual(interpolate(points, t), error)
        for t in (.99, 16.01):
            with self.assertRaises(ValueError):
                interpolate(points, t)

    def test_cost_waits_for_all_schemes(self):
        rows = [dict(scheme="gkr", flux="exact", test=t, n=str(n), cfl=str(z.case_cfl("gkr", t, n)),
                     cpu_s=str(n / 1e4), l1=str(1 / n))
                for t in ("smooth", "sod") for n in z.SIZES[t]]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cost.png"
            self.assertIn("eno3 smooth", plot_hw.cost("eno3", rows, path))
            self.assertFalse(path.exists())
            rows += [dict(r, scheme="eno3", flux="hllc", cfl="0.4") for r in rows]
            self.assertEqual(plot_hw.cost("eno3", rows, path), [])
            self.assertTrue(path.is_file())

    def test_status_report(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(hw, "HW", Path(tmp)):
            hw.status()
            text = (Path(tmp) / "status.md").read_text()
        for item in hw.REPORTS.values():
            self.assertIn(f"## {item}", text)
        self.assertIn("maccormack_k0 sod", text)


if __name__ == "__main__":
    unittest.main()
