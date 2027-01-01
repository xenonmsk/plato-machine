"""Analytic and differential controls, outside any scored run."""

import math
import sys
import unittest
from decimal import Decimal as D
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from methods import call, evaluate, least_squares
from race import inside, tiles
from score import same


class Controls(unittest.TestCase):
    def test_fall_from_rest(self):
        # For q=(-r,r,0), r''=-5/(4r^2). With r=cos(phi)^2 and r(0)=1,
        # t=(phi+sin(phi)cos(phi))/sqrt(5/2).
        phi = math.pi / 6
        t = (phi + math.sin(phi) * math.cos(phi)) / math.sqrt(2.5)
        for p in (128, 256):
            _, _, _, a = call(0, 0, t, 2, bits=p)
            q = np.array([int(v) / (1 << p) for v in a[1:]])
            v = math.sqrt(2.5 / 3)
            np.testing.assert_allclose(q, [-0.75, 0, 0.75, 0, v, 0, -v, 0], rtol=0, atol=1e-14)

    def test_qr(self):
        A = [[D(3), D(1), D(4)], [D(3), D(-2), D(1)], [D(0), D(1), D(1)], [D(1), D(0), D(0)]]
        sol = [D(-3), D(5), D(1)]
        y = [sum(x * b for x, b in zip(row, sol)) for row in A]
        self.assertLess(max(abs(x - b) for x, b in zip(least_squares(A, y), sol)), D("1e-22"))

    def test_grid(self):
        for level in [6, 7]:
            points = [p for tile in tiles(level) for p in tile]
            self.assertEqual(len(points), len(set(points)))
            self.assertEqual(
                set(points),
                {
                    (i, j)
                    for i in range(1, 2**level)
                    for j in range(1, 2**level)
                    if 3 * (i * i + j * j) * (3 / 2**level) ** 2 < 2.5
                },
            )
            self.assertTrue(all(inside(*p, level) for p in points))

    def test_two_jacobians(self):
        for peak in [0, 1]:
            a = np.array([0.76, 0.40, 22.0])
            _, _, j = evaluate(a, peak)
            for i in range(2 if peak else 3):
                h = 1e-7 * np.eye(3)[i]
                diff = (evaluate(a + h, peak)[1] - evaluate(a - h, peak)[1]) / (2e-7)
                np.testing.assert_allclose(diff, j[:, i], atol=1e-5, rtol=5e-5)

    def test_distinct(self):
        a = dict(T_star="1.5", sides=["0.6", "0.9"])
        self.assertTrue(same(a, dict(a, T_star="1.50000000001")))
        self.assertFalse(same(a, dict(a, sides=["0.61", "0.9"])))


if __name__ == "__main__":
    unittest.main()
