import unittest

from check_zachet import NAMES, RULES, audit, matches, numeric


class ChecklistTests(unittest.TestCase):
    def test_inventory(self):
        self.assertEqual(len(RULES), 49)
        self.assertEqual(set(RULES), set(NAMES))
        result, _ = audit(set(), {}, "", 3, set())
        self.assertEqual({n for n, (s, _) in result.items() if s == "Вручную"},
                         {"1.4", "2.5", "8.3"})
        self.assertFalse(any(s == "Прошёл" for s, _ in result.values()))

    def test_glob(self):
        files = {"Makefile", "src/CMakeLists.txt", "docs/konspekt/a/b.pdf"}
        self.assertEqual(matches(files, "**/Makefile"), ["Makefile"])
        self.assertEqual(matches(files, "**/CMakeLists.txt"), ["src/CMakeLists.txt"])
        self.assertFalse(matches(files, "docs/konspekt/*.pdf"))

    def test_markers_and_queue(self):
        text = ("// CHECK" + ": INPUT_PARSE\n") * 2
        code = {"src/input.cpp": text, "cluster/job.sh": "#S" + "BATCH\ndependency=" + "afterok"}
        result, markers = audit(set(code), code, "", 2, {"a"})
        self.assertEqual(len(markers["INPUT_PARSE"]), 2)
        for n in ("1.3", "1.5", "1.6"):
            self.assertEqual(result[n][0], "Прошёл")
        self.assertEqual(result["8.2"][0], "Не прошёл")

    def test_order(self):
        rule = RULES["6.1"]["checks"][0]
        data = [dict(scheme="godunov", test="smooth", n=n, l1=e)
                for n, e in [(160, .01), (20, .01), (80, .02)]]
        self.assertTrue(numeric(rule, data)[0])
        self.assertFalse(numeric(rule, data + data[:1])[0])
        self.assertFalse(numeric(rule, data[:1])[0])
        data[0]["l1"] = .019
        self.assertFalse(numeric(rule, data)[0])

    def test_cartesian_product(self):
        rule = RULES["4.7"]["checks"][0]
        data = [dict(scheme="godunov", test=t, n="100", flux=f)
                for t in rule["need"]["test"] for f in rule["need"]["flux"]]
        self.assertTrue(numeric(rule, data)[0])
        self.assertIn("29 из 30", numeric(rule, data[1:] + data[1:2])[1])

    def test_all_bounds(self):
        for item in RULES.values():
            for rule in (item or {}).get("checks", []):
                if rule["type"] != "value":
                    continue
                with self.subTest(rule=rule):
                    row = {k.lower(): str(v) for k, v in rule["where"].items()}
                    field = rule["field"].lower()
                    upper = rule.get("max") is not None
                    bound = rule["max" if upper else "min"]
                    row[field] = str(bound)
                    self.assertTrue(numeric(rule, [row])[0])
                    bad = {**row, field: str(bound + (1 if upper else -1))}
                    self.assertFalse(numeric(rule, [bad, row])[0])
                    self.assertFalse(numeric(rule, [{**row, field: "nan"}])[0])

    def test_csv(self):
        files = {"results/table.csv", "results/compare/machine.txt"}
        for value, status in (("1", "Прошёл"), ("0", "Частично"), ("inf", "Частично")):
            text = "# comment\nSCHEME;CPU_S\ngk;" + value
            result, _ = audit(files, {}, text, 1, set())
            self.assertEqual(result["6.5"][0], status)
            self.assertIn("Linf", result["1.7"][1][0][1])
