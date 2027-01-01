"""Check the two log readers against the same synthetic three-arm trial."""

import json
import tempfile
import unittest
from pathlib import Path

import three_report
from score import score
from test_three_audit import fixture


class Reports(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)
        self.logs = fixture()
        for n, v in self.logs.items():
            raw = (
                json.dumps(v)
                if n.endswith(".json")
                else "".join(json.dumps(x) + "\n" for x in v)
            )
            (self.path / n).write_text(raw)

    def test_cuts(self):
        summary, _ = score(self.path, seconds=14)
        self.assertEqual(summary["union"], 0)
        self.assertEqual(summary["by_time"]["hybrid"]["unfinished"], 1)
        data = three_report.reconcile(self.path)
        self.assertEqual(data["scores"]["union"], 1)
        self.assertEqual([d["group"] for d in data["solutions"]], [1, 1, 1])
        self.assertTrue(data["solutions"][2]["fallback"])
        self.assertEqual(data["scores"]["by_time"]["hybrid"]["solver_outcomes"], 2)

    def test_offline_files(self):
        dest = self.path / "report"
        three_report.build(self.path, None, dest)
        self.assertNotIn("/*DATA*/null", (dest / "index.html").read_text())
        self.assertEqual(len((dest / "solutions.csv").read_text().splitlines()), 4)
        self.assertGreater(len((dest / "budgets.csv").read_text().splitlines()), 50)

    def test_unrelated_control(self):
        (self.path / "sofia-audit.jsonl").write_text('{"index":1,"root_sha256":"wrong"}\n')
        with self.assertRaisesRegex(ValueError, "Mismatched control"):
            three_report.reconcile(self.path, self.path)


if __name__ == "__main__":
    unittest.main()
