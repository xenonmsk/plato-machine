"""Negative controls for the exact-ratio equal-clock solver."""

import copy
import json
import unittest
from fractions import Fraction as Q

from solve import ARCHIVE, CASES, RAW, digest, region, reproduce, validate_sample


class Cases(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = json.loads(RAW.read_bytes())
        # Unit tests isolate the new checks. The CLI also validates the parent
        # mesh and all nine preceding intersections.
        cls.source = {
            case[:2]: (case, record)
            for case, record in zip(CASES, json.loads(ARCHIVE.read_bytes()), strict=True)
        }

    def test_domain(self):
        for a in (
            [3, 2, 1, 0],
            [1, 2, 1957, 2],
            [3, 1, 870, 4],
            [3, 1, 219, 1],
            [3, 2, 2716, 1],
            [3, 1, 217, True],
        ):
            with self.subTest(args=a), self.assertRaises(ValueError):
                region(a)

    def test_endpoints(self):
        for a, b, k, *_ in CASES:
            for q in (k, k + 1):
                self.assertEqual(region((a, b, q, 1)), (a, b, Q(q), 1))

    def test_profiles(self):
        validate_sample(self.rows)
        with self.assertRaises(ValueError):
            validate_sample(self.rows[::-1])
        with self.assertRaises(ValueError):
            validate_sample(self.rows[:-1])

    def test_rational_and_long(self):
        for row in self.rows[::3]:
            r = reproduce(self.source, row)
            self.assertEqual(r["launches"][0]["windings"][1], 2)
            self.assertEqual(r["launches"][1]["windings"][1], -2)
            self.assertLess(Q(r["launches"][1]["angular_momentum"][1]), 0)
            self.assertGreater(Q(r["launches"][0]["angular_momentum"][0]), 0)
        for row in self.rows[2::3]:
            self.assertEqual(Q(row["ratio"]).denominator, 10**23 + 1)

    def test_false_output(self):
        row = copy.deepcopy(self.rows[0])
        row["period"][1] = "0"
        with self.assertRaises(ValueError):
            reproduce(self.source, row)

    def test_forged_evidence(self):
        for fault in ("mass", "orientation", "hash"):
            row = copy.deepcopy(self.rows[0])
            r = row["receipt"]
            if fault == "mass":
                r["center"][0] += 2**193
            if fault == "orientation":
                lines = r["flights"][1][1].splitlines()
                lines[24] = "0 0"
                r["flights"][1][1] = "\n".join(lines) + "\n"
            row["sha256"] = digest(r) if fault != "hash" else "0" * 64
            with self.subTest(fault=fault), self.assertRaises(ValueError):
                reproduce(self.source, row)


if __name__ == "__main__":
    unittest.main()
