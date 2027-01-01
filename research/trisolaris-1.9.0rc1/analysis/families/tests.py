"""Run with Python from a source checkout. Only the standard library is required."""

import math
import unittest
from dataclasses import replace
from fractions import Fraction as Q
from itertools import combinations, product

from action import area, parameters
from finite import (
    GRID,
    PLANE,
    Record,
    compare,
    displacement,
    distance,
    node_period,
    packing,
    pair_ratio,
    parse,
    phase_box,
)
from report import calculate


class Bounds(unittest.TestCase):
    def test_malformed(self):
        for bad in ('{"a":1,"a":2}', "NaN", "Infinity"):
            with self.assertRaises(ValueError):
                parse(bad)
        with self.assertRaises(ValueError):
            displacement([(Q(-1), Q(1))], Q(1, 3))
        with self.assertRaises(ValueError):
            node_period((Q(4), Q(4)), [(Q(1), Q(1))], Q(1, 100), -1)

    def test_node(self):
        # Four possible corners and one exact scale change.
        r = Q(1, 100)
        a, b = Q(-9, 10), Q(1)
        low, high = displacement([(a, b)], r)
        for s, t in product((-r, r), repeat=2):
            x, y = a + s, b + t
            v = (3 * (x + y) / (2 * (y - x))) ** 2
            self.assertLessEqual(low, v)
            self.assertLessEqual(v, high)
        self.assertEqual(displacement([(-3 * b, -3 * a)], 3 * r), (low, high))
        self.assertEqual(displacement([(Q(-1), Q(1))], 0), (0, 0))
        v = (3 * (a + b) / (2 * (b - a))) ** 2
        self.assertLessEqual(abs(displacement([(a, b)], 0)[0] - v), Q(1, GRID))

    def test_triangle(self):
        # A 3-4-5 right triangle with the right vertex at the origin.
        z = ["0:0"] * 2
        box = phase_box([["3:0"] * 2, z, z, ["4:0"] * 2])
        for j, x in [(0, Q(7, 50)), (2, Q(12, 25))]:
            self.assertLessEqual(box[j], x * PLANE)
            self.assertLessEqual(x * PLANE, box[j + 1])

    def test_scale_threshold(self):
        # A cover may contain two points exactly one diameter apart.
        d = PLANE // 4
        points = {"a": (0, 0, 0, 0), "b": (d, d, 0, 0), "c": (0, 1, 0, 1)}
        pack = packing(points)
        self.assertEqual([r["lower_bound"] for r in pack["scales"][:2]], [1, 2])
        self.assertEqual(len(pack["greedy"]), 2)

    def test_order_preserves_common_parent(self):
        # Parent uncertainty dwarfs the period difference between the children.
        a = Record("a", 1, 5, 2, 1, (Q(45),) * 2, (Q(5), Q(6)), (Q(7),) * 2)
        b = replace(a, name="b", branch=-1, period=(Q(44),) * 2, offset=(Q(6),) * 2)
        self.assertEqual(compare(a, b), "concordant")
        self.assertEqual(compare(a, replace(b, offset=(8, 8))), "discordant")
        self.assertEqual(compare(a, replace(b, offset=(7, 8))), "unresolved")
        self.assertIsNone(pair_ratio(a, replace(b, offset=(7, 8))))
        self.assertEqual(pair_ratio(a, b), (Q(65, 39), Q(65, 29)))
        with self.assertRaises(ValueError):
            compare(a, replace(b, parent=2))

    def test_pullback(self):
        # With du along Re(V), da along -Im(V), dx/du=-1 gives dα=1.
        v = [-1j, 0, 1, 0]
        self.assertAlmostEqual(area(v, 0.6, 0.1), 1)
        p = parameters(0.6, 0.1, v, 1, 2, 5)
        rotated = parameters(0.6, 0.1, [x * (3 + 4j) for x in v], 1, 50, 5)
        self.assertAlmostEqual(p["coefficient"], rotated["coefficient"])
        self.assertAlmostEqual(p["offset_coefficient"], rotated["offset_coefficient"])
        self.assertAlmostEqual(area([x.conjugate() for x in v], 0.6, 0.1), -1)


class Catalogue(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = calculate()

    def test_separation(self):
        p = self.data["packing.json"]
        boxes = {k: tuple(map(int, v)) for k, v in p["boxes"].items()}
        for s in p["scales"]:
            prefix = p["greedy"][: s["lower_bound"]]
            for (a, _), (b, _) in combinations(prefix, 2):
                if distance(boxes[a], boxes[b]) <= PLANE >> s["bits"]:
                    self.fail(f"Overcount at {s['bits']} for {a}, {b}")
        self.assertEqual(len(p["greedy"]), 315)

    def test_orders(self):
        pairs = self.data["orders.csv"]
        self.assertEqual(len(pairs), 5254)
        self.assertEqual({r["order"] for r in pairs}, {"concordant"})
        # Recheck just the order by sorting the rational midpoints once.
        groups = {}
        for r in self.data["exact.json"]:
            groups.setdefault(r["parent"], []).append(r)
        for rows in groups.values():

            def magnitude(row, key):
                return abs(sum(map(Q, row[key]))) / 2

            a = sorted(rows, key=lambda r: magnitude(r, "period_shift"))
            b = sorted(rows, key=lambda r: magnitude(r, "mean_offset_squared"))
            self.assertEqual(a, b)

    def test_sign_pairs(self):
        pairs = self.data["period-pairs.json"]
        self.assertEqual(len(pairs), 18)
        for p in pairs:
            self.assertEqual(math.gcd(p["ell"], 2 * p["m"]), 2)
            self.assertFalse(p["contains_four"])
        hard = next(p for p in pairs if p["m"] == 41)
        lo, hi = map(Q, hard["ratio_exact"])
        self.assertLess(Q("4.002347649361410"), lo)
        self.assertLess(hi, Q("4.002347649361424"))
        self.assertEqual(self.data["summary.json"]["sign_pairs"]["within_5_percent"], 16)


if __name__ == "__main__":
    unittest.main()
