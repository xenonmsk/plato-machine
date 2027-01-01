"""Rational controls for the approach certificates. No integration."""

from __future__ import annotations

import copy
import unittest
from fractions import Fraction as Q

from check import (
    BASE,
    HERE,
    Box,
    decide,
    decode,
    factors,
    inertia,
    order,
    read,
    stock,
    summarize,
)
from compare import compare, difference, matrix


class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.s = stock("S2")
        cls.root = read(BASE / "examples/proofs/S2.json")
        cls.raw = cls.s["approach_log"]

    def test_geometric_limits(self):
        for masses in ([1, 1, 1], [1, 2, 3], [8, 12, 15]):
            weights, total, c0, c1 = factors([Box(x) for x in masses])
            first = max(range(3), key=lambda i: weights[i].lo)
            for limit, height in ((c0, 0), (c1, 4)):
                edges = [Box(1)] * 3
                edges[first] = Box(height)
                v = inertia(weights, total, edges)
                self.assertEqual((v.lo, v.hi), (limit, limit))
        self.assertEqual(factors([Box(1)] * 3)[-1], 2)

    def test_ties(self):
        edges = [Box(0, 3), Box(1, 3), Box(4, 5)]
        v = order(edges, 1)
        self.assertEqual((v.lo, v.hi), (1, 3))
        self.assertEqual(order([Box(1), Box(1), Box(2)], 1).hi, 1)
        # Taking the second of three local minima can be too small.
        states = [[1, 10, 10], [10, 1, 10], [10, 10, 1]]
        self.assertEqual(min(sorted(row)[1] for row in states), 10)
        self.assertEqual(sorted(map(min, zip(*states)))[1], 1)

    def test_reject_missing_cover(self):
        a = self.raw.splitlines()
        for i in (0, 1, 11, 12, 16, -4, -2, -1):
            rows = a.copy()
            del rows[i]
            with self.assertRaises(ValueError):
                decode("\n".join(rows))

    def test_reject_alterations(self):
        for old, new in (
            ("approach_block 3 128", "approach_block 3 127"),
            ("approach_block 4 128", "approach_block 3 128"),
            ("approach_witness 2", "approach_witness 1"),
            ("approach_node 2", "approach_node 4"),
            ("approach_node 0 0 0 0 0", "approach_node 0 1 0 0 0"),
        ):
            self.assertIn(old, self.raw)
            with self.assertRaises(ValueError):
                decode(self.raw.replace(old, new))
        bad = copy.deepcopy(self.root)
        bad["arithmetic"]["root_box"]["half"] = ["4", "4"]
        with self.assertRaisesRegex(ValueError, "terminal time"):
            summarize(bad, self.raw)
        bad = copy.deepcopy(self.root)
        bad["arithmetic"]["mass_box"].reverse()
        with self.assertRaisesRegex(ValueError, "energy"):
            summarize(bad, self.raw)
        rows = self.raw.splitlines()
        rows[-1] = "approach_witness 2 1 8 0 0 1 0 0 0 1 0 0 0 1 0 0 0"
        with self.assertRaisesRegex(ValueError, "sample time"):
            summarize(self.root, "\n".join(rows))

    def test_scaling(self):
        s = self.s["summary"]
        self.assertEqual(s["energy"], -1)
        self.assertEqual(s["angular_momentum"], 0)
        for key, lo, hi in [
            ("shortest", ".0107249743", ".0107249744"),
            ("second", ".438916768", ".438916769"),
            ("inertia", ".233025076", ".233025077"),
        ]:
            v = Box(*s["minimum"][key])
            self.assertTrue(Q(lo) < v.lo <= v.hi < Q(hi))
            self.assertEqual(decide(v, Q(lo)), "holds")
            self.assertEqual(decide(v, Q(hi)), "violated")
            self.assertEqual(decide(v, (v.lo + v.hi) / 2), "unresolved")

    def test_q14_difference(self):
        root = HERE.parents[1] / "analysis/returns/examples"
        cases = [("plus", "14-positive-0"), ("minus", "14-negative-6")]
        for run in ("proof.json", "repeat.json", "mass.json"):
            rows = [(tag, root / k / "launch.json", root / k / run) for tag, k in cases]
            report = compare(rows)
            self.assertEqual(
                report["common_mass_radius_bits"], 310 if run == "mass.json" else 0
            )
            result = report["comparisons"][0]
            self.assertTrue(result["opposed_second_inertia"])
            self.assertEqual(
                result["strict_sign"], dict(shortest=-1, second=-1, inertia=1, period=1)
            )
        with self.assertRaises(ValueError):
            compare([("mismatch", rows[0][1], rows[1][2]), rows[1]])

    def test_cutoff_convention(self):
        self.assertEqual(decide(Box(1), Q(1)), "holds")
        self.assertEqual(decide(Box(0, 1), Q(1)), "unresolved")
        with self.assertRaises(ValueError):
            decide(Box(1), Q(0))

    def test_identification_limits(self):
        u = self.s["summary"]
        self.assertFalse(difference(u, u)["distinct_by_geometry"])
        v = copy.deepcopy(u)
        v["mass_center"].reverse()
        with self.assertRaisesRegex(ValueError, "mass centres"):
            matrix(dict(a=u, b=v))
        v = copy.deepcopy(u)
        v["minimum"]["second"] = [".6", ".7"]
        v["minimum"]["inertia"] = [".02", ".04"]
        d = difference(u, v)
        self.assertTrue(d["opposed_second_inertia"] and d["distinct_by_geometry"])
        self.assertFalse(d["distinct_by_period"])


if __name__ == "__main__":
    unittest.main()
