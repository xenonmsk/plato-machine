"""Check the inverse domain and adversarial changes without requiring Clang."""

import copy
import math
import unittest

from query import fixed, locate
from verify import (
    BASE,
    PI,
    B,
    Q,
    atan_series,
    check_record,
    compare,
    gap,
    load,
    points,
    solve,
)


class Replay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.saved = load("receipts.json")
        cls.report = solve(cls.saved)

    def test_archived_results(self):
        self.assertEqual(self.report, load("results.json"))
        compare(self.report)

    def test_boundary(self):
        self.assertEqual(
            locate(9, -1, self.report)["decision"], "one third mass on this branch"
        )
        self.assertIn("excluded", locate(8, -1, self.report)["decision"])
        for p, n in ((18, -2), (0, 1), (True, -1)):
            with self.assertRaises(ValueError):
                locate(p, n, self.report)
        with self.assertRaises(ValueError):
            fixed(Q(2501, 10000), self.report)

    def test_accurate_angles(self):
        self.assertLess(PI.r - PI.l, Q(1, 10**60))
        self.assertLess(PI.l, Q(355, 113))
        self.assertGreater(PI.r, Q(333, 106))
        with self.assertRaises(ValueError):
            atan_series(B(Q(1)), 30)

    def test_denominator(self):
        for d in range(3, 80):
            left, right, med = gap(B(Q(1, d) + Q(1, 5 * d * d), Q(1, d - 1)))
            self.assertEqual(med.denominator, d - 1)
            self.assertEqual(
                right.numerator * left.denominator - left.numerator * right.denominator, 1
            )
        for a in self.report["windows"]:
            p, n, _ = a["winding"]
            self.assertEqual(math.gcd(p, n), 1)
            self.assertEqual(a["rotation"], str(Q(-n, p - n)))

    def test_incomplete(self):
        d = copy.deepcopy(self.saved)
        del d["extra2-4"]
        with self.assertRaises(ValueError):
            solve(d)

    def test_wrong_mass(self):
        spec = dict(points())["fixed"]
        row = copy.deepcopy(self.saved["fixed"])
        row["center"][3] = "1/7"
        with self.assertRaises(ValueError):
            check_record(record=row, **spec)

    def test_reverse_angle(self):
        spec = dict(points())["near"]
        spec["adjust"] = -spec["adjust"]
        with self.assertRaises(ValueError):
            check_record(record=self.saved["near"], **spec)

    def test_damaged_geometry(self):
        d = copy.deepcopy(self.saved)
        lines = d["primary"].splitlines()
        lines[-2] = "0 0"
        d["primary"] = "\n".join(lines) + "\n"
        with self.assertRaises(ValueError):
            solve(d)

    def test_wrong_derivative(self):
        row = copy.deepcopy(self.saved["fixed"])
        lines = row["cube"].splitlines()
        for j in range(5, 9):
            lines[j] = "0 0"
        row["cube"] = "\n".join(lines) + "\n"
        with self.assertRaises(ValueError):
            check_record(record=row, **dict(points())["fixed"])

    def test_shortest(self):
        for label in ("first", "near"):
            z = self.report["solutions"][label]
            self.assertEqual(
                z["winding"], locate(*z["winding"][:2], self.report)["launch"]["winding"]
            )
        self.assertEqual(
            fixed(BASE, self.report)["excluded_T_through"], 10335078827260887111811627
        )


if __name__ == "__main__":
    unittest.main()
