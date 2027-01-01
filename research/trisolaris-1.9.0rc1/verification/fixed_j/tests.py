"""Stored receipt mutation tests and independent enumeration at small caps."""

import json
import math
import subprocess
import unittest
from fractions import Fraction as Q

from count import floor_sum, prefix
from query import classify, population
from verify import (
    BANDS,
    BASE,
    HERE,
    Box,
    certify,
    keys,
    minimum,
    neighbors,
    point_key,
    slope,
    verify,
)

RAW = json.loads((HERE / "receipts.json").read_bytes())
RECORDS = dict(zip(keys(), RAW, strict=True))


def freq(m):
    key = point_key(m)
    return slope(key, RECORDS[key])[1]


def change(raw, name):
    return "\n".join(
        name + " 0 0 0 0" if line.startswith(name + " ") else line for line in raw.splitlines()
    )


class Checks(unittest.TestCase):
    def test_cover(self):
        self.assertEqual(certify(RAW), json.loads((HERE / "results.json").read_bytes()))

    def test_mass_gaps(self):
        with self.assertRaises(ValueError):
            certify(RAW[1:])
        with self.assertRaises(ValueError):
            verify(("band", 3, BANDS), RAW[3])

    def test_rank(self):
        for k in [("wide",), point_key(BASE)]:
            bad = RECORDS[k]
            for i in range(3):
                bad = change(bad, "C0" + str(i))
            with self.assertRaises(ValueError):
                verify(k, bad)

    def test_false_branch(self):
        k = point_key(BASE)
        for key in ("xside", "yside", "lift", "clear", "outer", "spin", "shape", "z1", "z0"):
            with self.assertRaises(ValueError):
                verify(k, change(RECORDS[k], key))
        with self.assertRaises(ValueError):
            slope(k, change(RECORDS[k], "phi"))

    def test_phase(self):
        a = freq(BASE)
        self.assertEqual(classify(a, a, 2309, -34), "excluded")
        self.assertEqual(population(a, a, 10_000), (0, 0))
        with self.assertRaises(ValueError):
            classify(a, a, 4618, -68)
        self.assertEqual(classify(a, a, 48, 1), "excluded")
        t = Box(Q(1, 49))
        self.assertEqual(classify(t, t, 48, -1), "unresolved")
        self.assertEqual(population(t, t, 49), (0, 1))

    def test_shortest(self):
        a, b = freq(BASE - Q(1, 10**6)), freq(BASE + Q(1, 10**6))
        self.assertEqual(classify(a, b, 2309, -34), "unique interior mass")
        self.assertEqual(population(a, b, 10000), (20, 20))
        found = []
        for d in range(1, 10001):
            for k in range(math.ceil(a.lo * d), math.floor(b.hi * d) + 1):
                if math.gcd(k, d) == 1:
                    found.append((d, k))
        self.assertEqual((len(found), found[0]), (20, (2343, 34)))

    def test_count(self):
        for n in [0, 1, 48, 113]:
            for x in (Q(1, 4), Q(11, 19), Q(7, 102), Q(1, 49)):
                self.assertEqual(
                    floor_sum(n, x.numerator, x.denominator),
                    sum(math.floor(j * x) for j in range(1, n + 1)),
                )
                brute = sum(
                    math.gcd(k, d) == 1
                    for d in range(1, n + 1)
                    for k in range(1, math.floor(d * x) + 1)
                )
                self.assertEqual(prefix(n, x), brute)

    def test_farey(self):
        for width in [Q(1, 30), Q(1, 610), Q(1, 15500)]:
            for left in [Q(1, 33), Q(17, 88), Q(31, 103)]:
                gap = neighbors(Box(left, left + width))
                d = next(
                    k
                    for k in range(1, 110)
                    if math.ceil(left * k) <= math.floor((left + width) * k)
                )
                self.assertEqual(minimum(*gap), d)

    def test_bounds(self):
        for m in [Q(0), Q(-1, 8), Q(1, 4)]:
            with self.assertRaises(ValueError):
                point_key(m)

    @unittest.skipUnless((HERE / "build/inverse").is_file(), "native build required")
    def test_native_rejects(self):
        for key in [("point", 0, 1, 80, 110), ("point", 1, 4, 80, 110), ("band", 24, 24)]:
            p = subprocess.run([HERE / "build/inverse", *map(str, key)], capture_output=True)
            self.assertEqual(p.returncode, 2)


if __name__ == "__main__":
    unittest.main()
