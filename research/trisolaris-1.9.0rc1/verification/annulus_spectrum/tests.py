"""Negative controls on the symmetry reconstruction and the finite resonance test."""

import json
import re
import unittest
from fractions import Fraction
from itertools import product

from transport import HERE, bind, holdout, roots

# isort: split
from flint import arb as B
from isolation import shortest, verify
from rational_replay import check as independent
from reduce import physical
from resonances import SCALE, scan
from study import same
from study import test_pair as paired_score


class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((HERE / "sample/tangent.json").read_bytes())
        cls.inputs = roots() + json.loads((HERE / "sample/new-quarters.json").read_bytes())

    def test_wrong_origin(self):
        with self.assertRaises(ValueError):
            physical(self.inputs[1], self.data[0])

    def test_rehashed_corruptions(self):
        row = self.inputs[0]
        for field in ("J00", "Z11", "f2", "z0"):
            altered = re.sub(
                r"(?m)^" + field + r" .+$", field + " 1 0 0 0", self.data[0]["raw"]
            )
            with self.subTest(field=field), self.assertRaises(ValueError):
                physical(row, bind(row, altered))

    def test_rigid_tilts(self):
        row = self.inputs[0]
        # Negating the entire normal matrix preserves symplecticity.
        # The two rigid tilt identities must catch this.
        altered = re.sub(
            r"(?m)^(Z\d\d )(-?[\da-f]+) ",
            lambda m: m[1] + format(-int(m[2], 16), "x") + " ",
            self.data[0]["raw"],
        )
        with self.assertRaisesRegex(ValueError, "symmetry direction"):
            physical(row, bind(row, altered))

    def test_invalid_repeat(self):
        first, second = [physical(self.inputs[i], self.data[i]) for i in (0, 1)]
        with self.assertRaises(ValueError):
            same(first, second)
        with self.assertRaises(ValueError):
            independent(self.inputs[1], self.data[1], first)

    def test_wrong_heldout_sense(self):
        p, n, *_ = next(holdout())
        a, b = [physical(self.inputs[i], self.data[i])[2] for i in (38, 39)]
        paired_score(p, n, a, b)
        with self.assertRaises(ValueError):
            paired_score(p, n, b, a)

    def test_exact_resonances(self):
        for x in ((B(1) / 4, B(1) / 7, B(1) / 13), (B(1) / 7, B(2) / 9, B(1) / 7 + B(2) / 9)):
            self.assertEqual(scan(x, 4)["gap_lower"], 0)

    def test_integer_crossing(self):
        x = [B("0.4999 +/- 0.0002"), B("0.01"), B("0.03")]
        self.assertEqual(scan(x, 2)["gap_lower"], 0)

    def test_minimum_denominator(self):
        for d in range(3, 19):
            for m in range(1, d - 1):
                a, b = Fraction(m, d), Fraction(m + 1, d)
                q = shortest(a, b)["first_possible"]
                self.assertEqual(
                    q,
                    min(
                        s
                        for s in range(1, d + 1)
                        if any(a <= Fraction(k, s) <= b for k in range(s + 1))
                    ),
                )
                self.assertEqual(shortest(a, a)["first_possible"], a.denominator)
        with self.assertRaises(ValueError):
            verify(Fraction(1, 3), Fraction(1, 2), (0, 1), (2, 2))

    def test_brute_force(self):
        nums = (105, 206, 321)
        x = [B(n) / 1024 for n in nums]
        for q in range(1, 8):
            r = scan(x, q)
            vals = [
                sum(a * b for a, b in zip(nums, m, strict=True)) % 1024
                for m in product(range(-q, q + 1), repeat=3)
                if 0 < sum(map(abs, m)) <= q
            ]
            self.assertEqual(len(vals), 2 * r["triples"])
            self.assertEqual(r["gap_lower"], min(vals) * SCALE // 1024)


if __name__ == "__main__":
    unittest.main()
