"""Small algebraic controls. No orbit replay is required for these tests."""

import unittest

from verification.contraction import bound, fields
from verification.geometry import Interval, S, shape


class ProofTests(unittest.TestCase):
    def test_invalid_block_size(self):
        for block in (False, True, 0, -1, 1.5):
            with self.subTest(block=block), self.assertRaises(ValueError):
                bound([], [], 197, block)

    def test_joint_signs(self):
        # At a joint, subtract positions and add velocities of the two flights.
        rows = [[0] * 20 for _ in range(4)]
        for j in range(4):
            rows[1][4 * j] = 7
            rows[2][4 * j] = 11
        totals = [0] * 12
        for i, _, v, _ in fields(rows, False, 2):
            totals[i] += v
        self.assertEqual(totals[2:6], [-4, -4, 18, 18])

    def test_transverse_velocity_condition(self):
        rows = [[0] * 20 for _ in range(2)]
        rows[0][8] = 17
        rows[1][8] = 19
        residual = {i: v for i, _, v, _ in fields(rows, False, 1)}
        self.assertEqual((residual[0], residual[2]), (17, 19))

    def test_cannot_invert_interval_touching_zero(self):
        with self.assertRaises(ValueError):
            Interval(0, S).inv()

    def test_ambiguous_triangle(self):
        p = [0] * 20
        p[4] = S // 2
        with self.assertRaises(ValueError):
            shape([0] * 78, p, 1, 1, 197)
