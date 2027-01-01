"""Build the transport worker before running these controls."""

import copy
import gzip
import itertools
import tempfile
import unittest
from fractions import Fraction as Q
from math import prod
from pathlib import Path

from audit import audit, overlap, polarize
from flint import arb as B
from flint import ctx
from transport import RAYS, compute, dyadic, forward, prepare, ray

SEED = dict(vx=[500, 500], vy=[100, 100], T=[3, 4], scale=1000)


class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.s = compute(SEED, (200, 32, 0.043), 10**45, 1)

    def test_distinct(self):
        self.assertEqual(len(set(tuple(ray(*t)) for t in RAYS)), 20)
        self.assertEqual(ray(1, 2, 2), [0, 1, -1, 0])
        self.assertEqual(ray(1, 1, 2), [0, 1, 1, 0])

    def test_polarization(self):
        terms = [
            t for n in range(4) for t in itertools.combinations_with_replacement(range(4), n)
        ]
        v = {t: B(i - 16) for i, t in enumerate(terms)}
        rows = {}
        for key in RAYS:
            v0 = ray(*key)
            rows[key] = [
                sum((t * prod(v0[i] for i in m) for m, t in v.items() if len(m) == n), B(0))
                for n in range(4)
            ]
        self.assertEqual(polarize(rows), v)

    def test_time_and_energy(self):
        self.assertEqual(len(audit(self.s)["monomials"]), 35)
        self.assertEqual([r["steps"] for r in self.s["results"]], [1] * 20)
        sec = compute(SEED, (238, 36, 0.037), 10**49, 1)
        overlap(self.s, sec)
        audit(sec)

    def test_negative(self):
        for field, bad in [
            ("vx", [0, 1]),
            ("vy", [2, 1]),
            ("T", [False, 1]),
            ("vx", [1500, 1501]),
            ("scale", 0),
        ]:
            with self.assertRaises(ValueError):
                prepare({**SEED, field: bad}, RAYS[0])
        with self.assertRaises(ValueError):
            dyadic("1 0 -1 0")
        with self.assertRaises(ValueError):
            dyadic("1 abcdef 0 0")
        self.assertEqual(dyadic("-a -2 3 -4"), (Q(-5, 2), Q(3, 16)))

    def test_trace_and_context(self):
        old = ctx.prec, ctx.cap
        with tempfile.TemporaryDirectory() as d:
            out = forward(SEED, RAYS[0], (256, 37, 0.03), 10**55, Path(d))
            lines = gzip.decompress((Path(d) / out["trace"]).read_bytes()).splitlines()
            self.assertEqual(len(lines), 35 + 97 * out["steps"])
        self.assertEqual(old, (ctx.prec, ctx.cap))

    def test_tamper(self):
        b = copy.deepcopy(self.s)
        b["results"][2]["coefficients"][3][6] = [100 * b["scale"]] * 2
        with self.assertRaisesRegex(ValueError, "angular momentum"):
            audit(b)
        with self.assertRaisesRegex(ValueError, "disjoint"):
            overlap(self.s, b)
        b = copy.deepcopy(self.s)
        b["results"][2]["indices"] = [3, 3, 3]
        with self.assertRaisesRegex(ValueError, "ray mismatch"):
            audit(b)
        with self.assertRaisesRegex(ValueError, "different initial"):
            overlap(self.s, dict(self.s, seed=dict(SEED, T=[3, 5])))


if __name__ == "__main__":
    unittest.main()
