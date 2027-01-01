"""Mutation, transversality and exact inverse-query controls."""

import json
import subprocess
import unittest
from copy import deepcopy
from fractions import Fraction as Q

from bridge import HERE, B, parse, query
from domain import CASES
from lookup import select
from verify import ARCHIVE, REPORT, run, transverse

DATA = json.loads(ARCHIVE.read_bytes())
REPORTS = json.loads(REPORT.read_bytes())["studies"]


class Tests(unittest.TestCase):
    def test_complete(self):
        self.assertEqual(run(DATA), REPORTS)
        self.assertEqual(sum(r["oriented_cells"] for r in REPORTS), 152)

    def test_short_receipt(self):
        row = DATA[0]["cells"][0][1]
        with self.assertRaises(ValueError):
            parse(row.splitlines()[0], True)

    def test_missing_geometry(self):
        row = DATA[0]["cells"][0][1].splitlines()
        row[24] = "0 0"
        with self.assertRaises(ValueError):
            parse("\n".join(row), True)

    def test_reversed_sheet(self):
        row = deepcopy(DATA[0]["local"][0])
        row["records"].reverse()
        with self.assertRaises(ValueError):
            transverse(row, CASES[0], 0, False)

    def test_excessive_neighbourhood(self):
        row = deepcopy(DATA[0]["local"][0])
        row["profile"][1] = 43
        with self.assertRaises(ValueError):
            transverse(row, CASES[0], 0, False)

    def test_no_wide_extrapolation(self):
        self.assertEqual(
            select(3, 1, Q(2), 217, 1, CASES[0], DATA[0])["ordering"], "unresolved"
        )
        self.assertEqual(
            select(3, 1, Q(2), 216, 1, CASES[0], DATA[0])["conclusion"], "unresolved"
        )

    def test_rational_neighbours(self):
        for case, record, study in zip(CASES, DATA, REPORTS, strict=True):
            a, b = case[:2]
            for example, order in zip(
                study["local"][1]["rational_examples"],
                ["direct shorter", "retrograde shorter"],
                strict=True,
            ):
                t = select(a, b, Q(6 - a - b), example["inner"], example["outer"], case, record)
                self.assertEqual(t["ordering"], order)
                self.assertEqual(len(t["launches"]), 2)

    @unittest.skipUnless((HERE / "build/clock").exists(), "native verifier unavailable")
    def test_input_sign(self):
        q = query("box", 3, 1, 217, 1, [B(i) for i in (1, -1, 1, 1, 1)])
        result = subprocess.run([HERE / "build/clock"], input=q, capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("sign", result.stderr)


if __name__ == "__main__":
    unittest.main()
