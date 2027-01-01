"""Negative arithmetic controls and checks of the archived patches."""

import copy
import unittest
from fractions import Fraction as Q

from certify import BASE, HERE, I, audit, check, inputs, inverse_patch, parse_output, read
from infer import infer
from secants import test_shift as check_shift


class Tests(unittest.TestCase):
    def setUp(self):
        self.src = BASE / "examples/inputs/s01.json"
        self.old = BASE / "examples/proofs/s01.json"
        self.main = read(HERE / "examples/s01.json")

    def test_patches(self):
        boxes = []
        for name in ("s01", "unequal", "target"):
            file = name + ".json"
            obj = audit(
                BASE / "examples/inputs" / file,
                BASE / "examples/proofs" / file,
                read(HERE / "examples" / file),
            )
            r = obj["result"]
            self.assertGreater(Q(r["shape"]["determinant"][0]), 0)
            self.assertLess(Q(r["period_gradient"][1][1]), 0)
            self.assertEqual(r["shape"]["shape_radius_bits"], 44 if name == "target" else 39)
            _, table = parse_output(obj["output"])
            for old in boxes:
                self.assertFalse(table["y"].overlaps(old))
            boxes.append(table["y"])

    def test_repeat(self):
        second = audit(self.src, self.old, read(HERE / "examples/s01-repeat.json"))
        (a, u), (b, v) = [parse_output(r["output"]) for r in (self.main, second)]
        self.assertNotEqual(a["arcs"], b["arcs"])
        self.assertNotEqual(second["settings"][2], self.main["settings"][2])
        for key in ("x", "y", "half"):
            for suffix in ("", "_nominal", "_b", "_c"):
                self.assertTrue(u[key + suffix].overlaps(v[key + suffix]))

    def test_inference(self):
        r = audit(self.src, self.old, self.main)
        center = list(map(Q, r["result"]["center"][:2]))
        for a, b in infer(r, center):
            self.assertTrue(Q(a) < 1 < Q(b))
        center[0] += Q(1, 1 << 40)
        shifted = infer(r, center)
        self.assertLess(Q(shifted[0][1]), 1)
        center[0] += Q(1, 1 << 37)
        with self.assertRaises(ValueError):
            infer(r, center)

    def test_exact_release(self):
        pairs = infer(
            audit(self.src, self.old, self.main),
            [Q("0.0026853656888"), Q("0.42051392341346")],
        )
        for (lo, hi), (lower, upper) in zip(pairs, [(-923, -889), (-570, -137)], strict=True):
            self.assertLess(Q(lower, 10**14), Q(lo) - 1)
            self.assertLess(Q(hi) - 1, Q(upper, 10**14))

    def test_secants(self):
        for i in range(2):
            check_shift(i, HERE / "checks", False)

    def test_inverse(self):
        square = [[I(2), I(0)], [I(0), I(3)]]
        answer = inverse_patch(square, 0, Q(1, 64))
        self.assertEqual(Q(answer["lower_lipschitz"]), 2)
        self.assertEqual(answer["shape_radius_bits"], 6)
        with self.assertRaises(ValueError):
            inverse_patch(square, Q(1, 16), Q(1, 64))
        with self.assertRaises(ValueError):
            inverse_patch([square[0], square[0]], 0, Q(1, 64))
        with self.assertRaises(ValueError):
            inverse_patch([[I(1), I(-3, 3)], [I(0), I(2)]], 0, Q(1, 64))

    def test_damaged_receipts(self):
        for key in ("release_sha256", "anchor_sha256"):
            with self.assertRaises(ValueError):
                audit(self.src, self.old, dict(self.main, **{key: "0" * 64}))
        fake = copy.deepcopy(self.main)
        fake["result"]["shape"]["shape_radius_bits"] = 1
        with self.assertRaises(ValueError):
            audit(self.src, self.old, fake)

    def test_failed_guards(self):
        report, center, _ = inputs(self.src, self.old)
        for field in ("x_nominal", "mass2", "distance", "inclusion", "lever", "x_b"):
            changed = "\n".join(
                field + " 0 0 1 0" if row.startswith(field + " ") else row
                for row in self.main["output"].splitlines()
            )
            with self.assertRaises(ValueError):
                check(report, center, 34, changed)
        with self.assertRaises(ValueError):
            check(report, center, 32, self.main["output"])


if __name__ == "__main__":
    unittest.main()
