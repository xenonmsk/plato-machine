"""Structural checks, signed derivatives, enumeration and deliberate failures."""

import json
import math
import unittest

from census import census, cut, ranks, sum_floor
from count_check import alternative, triangle
from monotone import HERE, RECORD, Box, Q, audit, slopes


class Checks(unittest.TestCase):
    def test_signs(self):
        self.assertEqual(audit()[0], [["0.6077441", "1.3912876"], ["-1.0161727", "-0.9004129"]])

    def test_missing_or_different_cell(self):
        base = json.loads(RECORD.read_bytes())
        raw = (HERE / "sample/0.txt").read_text()
        for sample, row in (
            (raw, base[1]),
            (raw.strip()[:-1], base[0]),
            (raw.replace("P00", "P01"), base[0]),
        ):
            with self.assertRaises(ValueError):
                slopes(sample, row, 0)

    def test_extreme_slope(self):
        base = json.loads(RECORD.read_bytes())
        raw = (HERE / "sample/0.txt").read_text()
        new = "\n".join(
            "P00 ffff 0 0 0" if line.startswith("P00 ") else line for line in raw.splitlines()
        )
        with self.assertRaises(ValueError):
            slopes(new, base[0], 0)

    def test_floor_algorithms(self):
        for a in range(1, 25):
            for b in range(1, 38):
                if math.gcd(a, b) != 1:
                    continue
                n = 73
                exact = sum(a * i // b for i in range(1, n + 1))
                self.assertEqual(sum_floor(a, b, n), exact)
                self.assertEqual(triangle(n, a, b), exact)

    def test_direct_enumeration(self):
        source = ranks()
        lo, hi = Q(1, 10), Q(1, 8)
        for limit in (10, 68, 100, 500, 1000):
            pairs = sum(
                math.gcd(p, j) == 1 and source[lo].hi < Q(j, p) < source[hi].lo
                for p in range(1, limit + 1)
                for j in range(1, p // 48 + 1)
            )
            self.assertEqual(census(lo, hi, limit, source), pairs)
            self.assertEqual(alternative(limit, source[lo], source[hi]), pairs)

    def test_unresolved_cut(self):
        with self.assertRaises(ValueError):
            cut(Box(Q(1, 128)), 128)

    def test_launch(self):
        from cancel import check
        from gap import exclusion

        row = json.loads((HERE / "sample/nearest.json").read_bytes())
        actual = check((2309, -34, 80, 112), row["receipt"])
        self.assertEqual(actual, row["orbit"])
        self.assertTrue(
            Q(124999, 1000000) < Q(actual["mass"][0]) < Q(actual["mass"][1]) < Q(1, 8)
        )
        limit, _, minJ = exclusion(Q(1, 8), ranks()[Q(1, 8)])
        self.assertEqual(limit, 17395127200652768899529)
        self.assertGreater(minJ, Q(8766, 10**48))

    def test_time_optimization(self):
        from optimum import LIMITS, optimize, study

        s = study()
        self.assertEqual(optimize(s, 48)["status"], "empty")
        self.assertEqual(
            optimize(s, 10**15)["windings"], [51611048777435, -759982880912, -759982880912]
        )
        self.assertEqual(optimize(s, 10**6)["windings"], [659346, -9709, -9709])
        self.assertEqual(optimize(s, 10**26)["status"], "unresolved rotation")
        for cap in LIMITS:
            self.assertEqual(optimize(s, cap)["status"], "unique maximum")

    def test_threshold(self):
        from cancel import check

        z = json.loads((HERE.parent / "hierarchy/sample/zero.json").read_bytes())[0]
        self.assertEqual(check((48, -1, 80, 112), z["receipt"]), z["orbit"])
        self.assertEqual(
            z["orbit"]["mass"],
            ["0.1406346264317653760341048242", "0.1406346264317653760341048243"],
        )


if __name__ == "__main__":
    unittest.main()
