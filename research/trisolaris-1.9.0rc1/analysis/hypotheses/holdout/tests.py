"""Check holdout selection, signs, comparison criteria and rejection controls."""

import json
import unittest

from select_cases import select
from verify import ROOT, orbit, shape, targets, verify


class Holdout(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records = json.loads((ROOT / "receipts.json").read_bytes())
        cls.cases = targets()

    def test_design(self):
        self.assertEqual(select(), [r["abc_p_n"] for r in self.cases])
        self.assertEqual(shape([37, 1, 57]), shape([114, 74, 2]))

    def test_table(self):
        report = verify(self.records)
        self.assertEqual(report, json.loads((ROOT / "results.json").read_bytes()))
        self.assertEqual(
            report["summary"], dict(correct_sign=4, beats_ten=4, under_ten_percent=4)
        )
        self.assertEqual(
            [sum(c["scores"][i]["hit"] for c in report["cases"]) for i in range(4, 9)],
            [1, 3, 3, 3, 4],
        )

    def test_missing_or_reversed(self):
        for rows in (self.records[:-1], self.records[::-1]):
            with self.assertRaises(ValueError):
                verify(rows)

    def test_recomputed_digest(self):
        a = self.records[0]
        text = chr(10).join(
            "period 1 0 0 0" if s.startswith("period ") else s for s in a["raw"].splitlines()
        ) + chr(10)
        modified = orbit.witness("half", a["inputs"], text)
        with self.assertRaises(ValueError):
            verify([modified] + self.records[1:])


if __name__ == "__main__":
    unittest.main()
