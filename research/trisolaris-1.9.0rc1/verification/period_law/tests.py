"""Negative controls, exact identities and checks on stored half-turns."""

import copy
import hashlib
import json
import unittest
from fractions import Fraction as Q
from unittest.mock import patch

import comparison
import series


class Identities(unittest.TestCase):
    def test_binomial(self):
        t = series.constant(1).shift(1)
        factor = (1 + t).power(Q(-3, 2))
        self.assertEqual(factor * factor * (1 + t) * (1 + t) * (1 + t), series.constant(1))
        with self.assertRaises(ValueError):
            (t + 2).power(-1)

    def test_label_exchange(self):
        f = Q(2, 5)
        self.assertEqual(series.check(f, Q(7, 4)), series.check(f, Q(-7, 4)))

    def test_adjacent_family(self):
        from masses import target

        for n in (128, 10000, 10**12):
            a, b, c = target(n)
            self.assertTrue(c == a + b and a > b > 0)
            contrast = Q(a - b, a + b)
            leading2 = comparison.ROOT**3 * 4 / contrast**6
            self.assertTrue(n * n < leading2 < (n + 1) ** 2)
        with self.assertRaises(ValueError):
            target(1)

    def test_exceptional_fraction(self):
        beta = Q(57, 238)

        def c4(b):
            return series.coefficients(b, comparison.ROOT)[1]

        self.assertGreater(c4(beta - Q(1, 10000)), 0)
        self.assertLess(c4(beta + Q(1, 10000)), 0)
        self.assertEqual(c4(beta), 0)
        self.assertGreater(series.coefficients(beta, comparison.ROOT)[2], 0)

    def test_incorrect_identity(self):
        with patch.object(series, "coefficients", return_value=(0, 0, 0)):
            with self.assertRaisesRegex(ValueError, "coefficient mismatch"):
                series.check(Q(1, 2), 1)

    def test_residual_gate(self):
        with patch.object(series, "solve_inner", return_value=series.S()):
            with self.assertRaisesRegex(ValueError, "residual degree"):
                series.run(Q(3, 5), Q(3), 1)
        self.assertEqual(series.DEG.get(), 25)


class Comparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = json.loads((comparison.HERE / "receipts.json").read_bytes())

    def test_replay(self):
        record = comparison.inspect(self.rows)
        self.assertEqual(record, json.loads((comparison.HERE / "results.json").read_bytes()))
        self.assertEqual(len(record["comparisons"]), 7)
        for entry in record["comparisons"]:
            self.assertLess(
                Q(entry["sixth"]["relative_error"][1]), Q(entry["leading"]["relative_error"][0])
            )
            self.assertLess(Q(entry["sixth"]["relative_error"][1]), Q(8, 1000))
            self.assertEqual(
                Q(entry["sixth"]["scaled_gap"][0]) > 0, Q(entry["T_minus_T_plus"][0]) > 0
            )

    def test_missing_sense_or_exchange(self):
        for corrupt in (self.rows[:1], self.rows[::-1], self.rows + [self.rows[0]]):
            with self.assertRaises(ValueError):
                comparison.inspect(corrupt)

    def test_rehashed_forgery(self):
        rows = copy.deepcopy(self.rows)
        lines = rows[0]["raw"].splitlines()
        i = next(j for j, line in enumerate(lines) if line.startswith("period "))
        lines[i] = "period 0 0 0 0"
        rows[0]["raw"] = "\n".join(lines) + "\n"
        rows[0]["sha256"] = hashlib.sha256(rows[0]["raw"].encode()).hexdigest()
        with self.assertRaises(ValueError):
            comparison.inspect(rows)


if __name__ == "__main__":
    unittest.main()
