"""Regression tests with the eight published tables, without ODE integration."""

import copy
import json
import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

from catalogue import HERE, audit, gap, rotation, sources, tables
from prove import check, check_sample, fingerprint, profile, unique
from validate import I, dyadic, extended_order, inverse, matched, multiples


class Algebra(unittest.TestCase):
    def test_pure_and_mixed_resonances(self):
        self.assertEqual(extended_order([I(0), I(Q(5, 4))]), 3)
        self.assertEqual(extended_order([I(-1), I(Q(7, 4))]), 2)
        self.assertEqual(extended_order([I(Q(1, 3)), I(Q(1, 3))]), 1)
        self.assertEqual(extended_order([I(-2), I(Q(1, 3))]), 1)
        self.assertEqual(gap(Q(2, 7), Q(1, 7), 3), (0, 1, -2))

    def test_enclosures(self):
        for z in [I(-2, Q(-19, 10)), I(Q(1, 7), Q(1, 6)), I(Q(-1, 9), Q(3, 13))]:
            cs = multiples(z, 24)
            for x in [z.lo, z.hi, (z.lo + z.hi) / 2]:
                a, b = Q(2), x
                for c in cs:
                    self.assertTrue(c.contains(a))
                    a, b = b, x * b - a

    def test_rejections(self):
        with self.assertRaises(ValueError):
            inverse([[I(1)] * 3 for _ in range(3)])
        with self.assertRaises(ValueError):
            profile([96, 75, 79, 60, ".01"])
        with self.assertRaises(ValueError):
            unique([("a", 0), ("a", 0)])
        with self.assertRaises(ValueError):
            dyadic("1 1 -1 0")
        self.assertFalse(rotation("123", "123123"))
        self.assertFalse(matched({"landing": [["0", "1"]]}, {"domain": [["0", "2"]]}))


class Audit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.files = tables(folder)
        cls.rows, _ = sources(cls.files)
        cls.angles = cls.files["res_eig_angles.txt"]
        cls.sample = json.loads((HERE / "sample.json").read_text(), object_pairs_hook=unique)

    def test_full_screen(self):
        summary, rows = audit(self.files)
        self.assertEqual(len(rows), 971)
        self.assertEqual(summary["period_groups"], 685)
        self.assertEqual(summary["binary64_real_one"], 178)
        self.assertEqual(summary["mode_swaps"], 8)
        self.assertEqual(summary["nearest_24"]["row"], 206)
        self.assertEqual(summary["boundary_rows"], [206, 456, 457])

    def test_success(self):
        results = {s["row"]: check(s, self.rows, self.angles) for s in self.sample}
        check_sample(results)
        results[7]["domain"] = results[1]["domain"]
        with self.assertRaisesRegex(ValueError, "half-period"):
            check_sample(results)

    def test_bad_eigenvalue(self):
        data = copy.deepcopy(self.files)
        data["res_eig_angles.txt"][7] = "0.45"
        with self.assertRaisesRegex(ValueError, "frequency"):
            audit(data)

    def test_missing_row(self):
        data = copy.deepcopy(self.files)
        del data["Eight_num.txt"][0]
        with self.assertRaisesRegex(ValueError, "row count"):
            audit(data)

    def test_record_binding(self):
        for key, value in [
            ("row", 2),
            ("input_sha256", "0" * 64),
            ("exclusion", ["2", "0 0 0 0"]),
        ]:
            r = copy.deepcopy(self.sample[0])
            r[key] = value
            with self.assertRaisesRegex(ValueError, "digest mismatch"):
                check(r, self.rows, self.angles)
            r["record_sha256"] = fingerprint(r)
            with self.assertRaises(ValueError):
                check(r, self.rows, self.angles)

    def test_corrupted_flight(self):
        for k in (1, 2, 27):
            r = copy.deepcopy(self.sample[0])
            r["flight"][k] = "0 0 0 0"
            r["record_sha256"] = fingerprint(r)
            with self.assertRaises(ValueError):
                check(r, self.rows, self.angles)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("Pass the directory containing the eight tables")
    folder = Path(sys.argv.pop(1))
    unittest.main()
