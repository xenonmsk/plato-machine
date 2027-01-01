"""Mutations and counts checked in the opposite order by inclusion-exclusion."""

import json
import math
import unittest
from fractions import Fraction as Q

from region import RECORD, bound, caps, count, cover, cube_up

ROWS = json.loads(RECORD.read_bytes())


def divisors(m):
    terms = [(1, 1)]
    j = 2
    while j <= m:
        if m % j == 0:
            terms += [(f * j, -sign) for f, sign in terms]
            while m % j == 0:
                m //= j
        j += 1
    return terms


def independent(k):
    limits = list(caps(Q(1), 10000, k))
    total = 0
    for n in range(1, max(p for p, _ in limits) // 48 + 1):
        intervals = sorted(
            (math.isqrt(math.ceil(n * n / z) - 1) + 1, p)
            for p, z in limits
            if n * n <= p * p * z
        )
        end = 0
        for a, b in intervals:
            start = max(a - 1, end)
            if start < b:
                total += sum(sign * (b // j - start // j) for j, sign in divisors(n))
                end = b
    return 2 * total


class Region(unittest.TestCase):
    def test_angular_momentum_constraint(self):
        from cancel import HERE, check

        raw = json.loads((HERE / "sample/zero.json").read_bytes())[0]["receipt"]
        key = (48, -1, 80, 112)
        self.assertEqual(check(key, raw)["p"], 48)
        with self.assertRaises(ValueError):
            check(key, raw.replace("zero 1 ", "quarter 1 "))
        with self.assertRaises(ValueError):
            check((48, 1, 80, 112), raw)
        with self.assertRaises(ValueError):
            check(key, raw.replace("success", "inconclusive"))

    def test_missing(self):
        for rows in (ROWS[:-1], ROWS + [ROWS[-1]], ROWS[::-1]):
            with self.assertRaises(ValueError):
                cover(rows)

    def test_mutations(self):
        for key, ball in (
            ("clear", "0"),
            ("large", "2"),
            ("r0", "1"),
            ("J22", "ff"),
            ("lift", "0"),
        ):
            raw = "\n".join(
                (key + " " + ball + " 0 0 0") if r.startswith(key + " ") else r
                for r in ROWS[0].splitlines()
            )
            with self.assertRaises(ValueError):
                cover([raw] + ROWS[1:])

    def test_uniform(self):
        self.assertEqual(cover(ROWS), ["0.8699271", "0.6017202", "0.9024833", "0.8507025"])
        r = Q(1, 10**6)
        z = bound(r, cube_up(r * r))
        self.assertGreater(z["lower"], Q(17499, 10000))
        self.assertLess(z["upper"], Q(17501, 10000))
        with self.assertRaises(ValueError):
            bound(Q(1, 47))
        with self.assertRaises(ValueError):
            bound(Q(1, 48), Q(1, 14))

    def test_independent_count(self):
        for k, num in ((Q(3, 32768), 225038), (Q(1, 1000000), 30028)):
            self.assertEqual(independent(k), num)
            self.assertEqual(count(1, 10000, k), num)

    def test_masses(self):
        for m in (Q(1, 10000), Q(7, 4), 5000):
            self.assertGreaterEqual(count(m, 200, Q(1, 1000)), 0)
        with self.assertRaises(ValueError):
            count(0, 1000, Q(1, 10))


if __name__ == "__main__":
    unittest.main()
