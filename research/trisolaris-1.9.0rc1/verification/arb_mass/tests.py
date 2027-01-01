"""Algebra, controls and negative tests for the mass verifier."""

import copy
import json
import unittest
from fractions import Fraction as Q

from audit import same_branch
from prove import HERE, inputs, inspect, parse, read_release, settings, unique
from rational import Interval as I
from rational import (
    dynamics,
    kinetic,
    multiply,
    nonresonance,
    quadratic,
    reduced_bounds,
    verify,
)

ROOT = HERE / "examples"
# Rounded indices in Maissouradze's summary.tex, in increasing order.
# These numbers are solely a cross-check after deriving the enclosures.
REFERENCE = {
    "S1": ("-0.874276", "0.953697"),
    "S2": ("-1.136444", "1.133656"),
    "S3": ("-0.670380", "1.117745"),
    "S4": ("-1.562489", "1.825753"),
    "S5": ("-1.641384", "-0.623188"),
    "S6": ("-1.003463", "1.432354"),
    "S7": ("-1.100091", "0.348190"),
}


def load(name):
    file = ROOT / "proofs" / (name + ".json")
    return json.loads(file.read_bytes(), object_pairs_hook=unique)


def fields(name):
    file = ROOT / "inputs" / (name + ".json")
    values, _ = read_release(file)
    result = load(name)
    counts, balls = parse(result["output"])
    params = result["parameters"]
    return balls, counts, values, params[3], params[6]


class Arithmetic(unittest.TestCase):
    def test_intervals(self):
        for a in (I(-3, -1), I(-1, 1), I(0, 1), I(3, 7)):
            for b in (I(-3, -1), I(-1, 1), I(0, 1), I(3, 7)):
                for x in (a.lo, (a.lo + a.hi) / 2, a.hi):
                    for y in (b.lo, (b.lo + b.hi) / 2, b.hi):
                        self.assertTrue((a * b).contains(x * y))
                        self.assertTrue((a - b).contains(x - y))
                        if not b.contains(0):
                            self.assertTrue((a / b).contains(x / y))
                    self.assertTrue(a.square().sqrt().contains(abs(x)))
        with self.assertRaises(ValueError):
            I(-1, 1).inverse()

    def test_dynamics(self):
        # Relative positions (3,0), (0,4) and speeds zero, masses 2,3,5.
        # Distances are 3,4,5 exactly. Compare direct accelerations.
        masses = list(map(I, [2, 3, 5]))
        energy, rel = dynamics(list(map(I, [3, 0, 0, 4])), masses)
        self.assertEqual(energy.lo, Q(6, 5) + Q(10, 3) + Q(15, 4))
        x1, y1 = -Q(5, 9) - Q(9, 125), Q(12, 125)
        x2, y2 = Q(6, 125), -Q(5, 16) - Q(8, 125)
        x3, y3 = Q(2, 9), Q(3, 16)
        for got, want in zip(rel, [x1 - x3, y1 - y3, x2 - x3, y2 - y3], strict=True):
            self.assertEqual((got.lo, got.hi), (want, want))
        g, inv = kinetic(masses)
        for i, row in enumerate(multiply(g, inv)):
            for j, val in enumerate(row):
                self.assertEqual((val.lo, val.hi), (int(i == j),) * 2)

    def test_spectrum(self):
        # z1,z2 = -1, 1 and then 1,3.
        self.assertEqual(quadratic(I(0), I(-1))[0], "simple_elliptic")
        self.assertEqual(quadratic(I(4), I(3))[0], "unstable")
        self.assertEqual(quadratic(I(0), I(1))[0], "unstable")
        # Repeated, at +2, at -2, or unresolved real vs complex.
        for sigma, product in [(I(2), I(1)), (I(2), I(0)), (I(-2), I(0)), (I(0), I(-1, 1))]:
            self.assertEqual(quadratic(sigma, product)[0], "unresolved")

    def test_rotated_quotient(self):
        # Exact symplectic blocks [[1,1],[d-1,d]] have index 4d-2.
        # Exchange the two planar vectors at the target brake.
        g = [[I(int(i == j)) for j in range(4)] for i in range(4)]
        u = [[I(int(i == j)) for j in range(8)] for i in range(8)]
        for i, d in enumerate((I("0.25"), I("0.625")), start=2):
            u[i][i + 4] = I(1)
            u[i + 4][i] = d - 1
            u[i + 4][i + 4] = d
        u = [u[i] for i in (2, 3, 0, 1, 6, 7, 4, 5)]
        for s, p in reduced_bounds(g[0], g[0], g[2], g[2], g, u):
            self.assertEqual((s.lo, s.hi), (-Q(1, 2),) * 2)
            self.assertEqual((p.lo, p.hi), (-Q(1, 2),) * 2)
        u[0][2] = I(2)
        with self.assertRaises(ValueError):
            reduced_bounds(g[0], g[0], g[2], g[2], g, u)

    def test_resonances(self):
        self.assertEqual(nonresonance([I(2), I(-1)]), 0)
        self.assertEqual(nonresonance([I(1), I(1)]), 1)
        self.assertEqual(nonresonance([I(-1), I(0)]), 2)
        self.assertEqual(nonresonance([I(0), I("0.5")]), 3)
        self.assertEqual(nonresonance([I("-0.81"), I("1.11")]), 4)

    def test_invalid_input(self):
        origin = dict(masses=["1", "1", "1"], x="0", y="1", T="2")
        for bad in (
            dict(masses=["1", "0", "1"]),
            dict(y="-1"),
            dict(x=True),
            dict(G="0.99"),
            dict(T="inf"),
            dict(y="1e-950"),
            dict(extra="2"),
        ):
            with self.assertRaises(ValueError):
                inputs(origin | bad)
        with self.assertRaises(ValueError):
            unique([("y", "0"), ("y", "1")])
        with self.assertRaises(ValueError):
            settings("short", 45, True, 0)
        with self.assertRaises(ValueError):
            settings("short", 45, 250, 0)


class Receipts(unittest.TestCase):
    def test_stored_cases(self):
        files = sorted((ROOT / "proofs").glob("*.json"))
        expected = set(REFERENCE) | {"target", "unequal", "s01", "row17"}
        self.assertEqual({p.stem for p in files}, expected)
        self.assertEqual({p.stem for p in (ROOT / "inputs").glob("*.json")}, expected)
        for path in files:
            key = path.stem
            with self.subTest(name=key):
                proof = inspect(ROOT / "inputs" / path.name, load(key))
                spec = proof["arithmetic"]["spectrum"]
                if key == "S6":
                    self.assertEqual(spec["comparisons"]["native"], "unresolved")
                    self.assertEqual(spec["comparisons"]["full"], "unresolved")
                    self.assertEqual(spec["comparisons"]["AD"], "simple_elliptic")
                    self.assertEqual(spec["comparisons"]["BC"], "simple_elliptic")
                if key in REFERENCE:
                    self.assertGreater(proof["parameters"][6], 0)
                    self.assertEqual(spec["classification"], "simple_elliptic")
                    self.assertEqual(spec["nonresonant_through"], 4)
                    for interval, printed in zip(
                        spec["reciprocal_indices"], REFERENCE[key], strict=True
                    ):
                        margin = Q("0.0000005")
                        self.assertTrue(
                            I(*interval).overlaps(I(Q(printed) - margin, Q(printed) + margin))
                        )
                else:
                    self.assertEqual(spec["classification"], "unstable")

    def test_archived_attribution(self):
        source = ROOT / "inputs" / "unequal.json"
        archived = load("unequal")
        before = copy.deepcopy(archived)
        current = inspect(source, archived)
        self.assertEqual(archived, before)
        self.assertEqual(current["credit"], before["credit"].replace("Machine", "machine", 1))
        self.assertEqual(inspect(source, current), current)
        with self.assertRaises(ValueError):
            inspect(source, dict(archived, credit="other author"))

    def test_branch_comparison(self):
        a = load("target")
        b = copy.deepcopy(a)
        same_branch(a, b)
        b["arithmetic"]["posterior_radius"] = "1"
        with self.assertRaises(ValueError):
            same_branch(a, b)

    def test_tampered_fields(self):
        args = fields("S2")
        for field, value in (
            ("v0", I(1)),
            ("U00", I(0)),
            ("C00", I(0)),
            ("a0", I(0)),
            ("mass1", I(1)),
            ("Dprime_upper", I(0)),
            ("trace", I(100)),
        ):
            changed = copy.deepcopy(args)
            changed[0][field] = value
            with self.subTest(key=field), self.assertRaises(ValueError):
                verify(*changed)
        with self.assertRaises(ValueError):
            verify(*args[:-1], args[-1] - 1)
        args[1]["simple"] = 0
        with self.assertRaises(ValueError):
            verify(*args)

    def test_mismatched_records(self):
        result = load("S2")
        with self.assertRaises(ValueError):
            inspect(ROOT / "inputs" / "S3.json", result)
        with self.assertRaises(ValueError):
            parse(result["output"] + "success\n")
        result["least_labelled_period"] = False
        with self.assertRaises(ValueError):
            inspect(ROOT / "inputs" / "S2.json", result)


if __name__ == "__main__":
    unittest.main()
