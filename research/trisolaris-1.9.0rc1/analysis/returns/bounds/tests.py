"""Regression and rejection tests on exact intervals. No trajectory search."""

from __future__ import annotations

import json
import tempfile
import unittest
from fractions import Fraction as Q
from pathlib import Path

from assess import (
    INPUT,
    PARENT,
    PLAN_SHA,
    PREDICTION,
    SCALE,
    VERIFIER,
    Box,
    cone,
    evaluate,
    from_receipt,
    frozen,
    normalized_modes,
    quartic,
    residual,
    sign,
)
from clock import compare, enclose_time, intersect
from envelope import compare as sample_bounds
from prove import parse
from tube import decode, encode, inverse_mid, unpack, window


def extract(path):
    o = json.loads(path.read_bytes())
    _, b = parse(o["output"])
    h = Q(1, 1 << o["parameters"][3])
    return unpack(b, [h] * 3, list(map(Q, o["release"]["masses"])))


class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.case = extract(PARENT)

    def test_blind_three_strips(self):
        center, radii, masses, q, v, a, U = self.case
        h = radii[0]
        left, right = Q(-1, 2), Q(1, 2)
        results = []
        for s, t in [(-1, left), (left, right), (right, 1)]:
            dx = ((s + t) * h) / 2
            c = [center[0] + dx, *center[1:]]
            shifted = [val - dx * (U[i + 4][0] + U[i + 4][2]) for i, val in enumerate(v)]
            result = window(c, [(t - s) * h / 2, h, h], masses, q, shifted, a, U)
            results.append(result["outcome"])
        self.assertEqual(results, ["excluded", "unique_rest", "excluded"])

    def test_inconclusive(self):
        c, h, m, q, v, a, U = self.case
        coarse = [[x + Box(-100, 100) for x in row] for row in U]
        self.assertEqual(window(c, h, m, q, v, a, coarse)["outcome"], "unresolved")

    def test_wrong_tangent(self):
        c, h, m, q, v, a, U = self.case
        wrong = [row[:] for row in U]
        wrong[4][0] = wrong[4][0] + 1
        with self.assertRaisesRegex(ValueError, "variation identity"):
            enclose_time(c, h, m, q, v, a, wrong)

    def test_parity(self):
        fake = {k: Box(1) for k in ("half_direct", "half_action", "half_intersection")}
        for q, chi, n in ((1, 2, 1), (14, 1, 7), (7, 2, 7)):
            r = compare(fake, fake, q)
            self.assertEqual((r["chi"], r["marks_to_rest"]), (chi, n))
            self.assertFalse(r["marker_verified_here"])
        for q in (0, -2, True, 2.0):
            with self.assertRaises(ValueError):
                compare(fake, fake, q)

    def test_interval_rejection(self):
        with self.assertRaises(ValueError):
            intersect(Box(1), Box(2))
        self.assertIsNone(inverse_mid([[Box(0)]]))
        with self.assertRaises(ValueError):
            decode('{"format":"a","format":"b"}')
        encoded = encode(self.case)
        self.assertEqual(encode(decode(json.dumps(encoded))), encoded)
        for key, val in (
            ("masses", ["1.0", "1", "2"]),
            ("center", [True, "1", "2"]),
            ("U", []),
            ("half", True),
        ):
            with self.assertRaises(ValueError):
                decode(json.dumps(dict(encoded, **{key: val})))
        c, h, m, q, v, a, U = self.case
        with self.assertRaises(ValueError):
            window(c, [True, *h[1:]], m, q, v, a, U)
        with self.assertRaises(ValueError):
            window(c, h, [Box(-1, 2), *m[1:]], q, v, a, U)

    def test_reference_clocks(self):
        wide = VERIFIER / "examples/proofs/S2.json"
        _, a, _ = from_receipt(INPUT, wide)
        _, b, _ = from_receipt(INPUT, PARENT)
        self.assertTrue(a["half_intersection"].overlaps(b["half_intersection"]))
        trial = window(*self.case)
        self.assertEqual(trial["outcome"], "unique_rest")
        self.assertLess(Q(trial["action_width_over_recentered"]), Q(37, 100))
        self.assertLess(Q(trial["clock"]["action_width_over_direct"]), Q(1, 10**11))

    def test_sign_boundary(self):
        z = Box(Q(1, 1000))
        self.assertEqual(cone([z, z / 3]), "positive")
        self.assertEqual(cone([z, z / 2]), "unresolved")
        self.assertEqual(cone([z, z * Q(54, 100)]), "unresolved")
        self.assertEqual(cone([-z, z]), "negative")
        self.assertEqual(cone([z * 2, z]), "outside")
        self.assertEqual(cone([Box(0), Box(0)]), "outside")
        self.assertEqual(sign(Box(-1, 0)), 0)
        self.assertTrue(residual(Box(-2), Box(-2))["margin_positive"])
        self.assertFalse(residual(Box(1), Box(-1))["margin_positive"])

    def test_plan_binding(self):
        with tempfile.TemporaryDirectory() as t:
            p = Path(t) / "plan.json"
            p.write_bytes(PREDICTION.read_bytes() + b" ")
            with self.assertRaisesRegex(ValueError, "different forecast"):
                frozen(p)
        with self.assertRaisesRegex(ValueError, "positive even"):
            evaluate(INPUT, PARENT, 7, "positive")
        with self.assertRaisesRegex(ValueError, "event record"):
            evaluate(INPUT, PARENT, 14, "positive")
        m = VERIFIER / "examples"
        with self.assertRaisesRegex(ValueError, "ordered masses"):
            evaluate(
                m / "inputs/S1.json", m / "proofs/S1.json", 14, "positive", verify_marks=False
            )

    def test_frozen_orientation(self):
        p = frozen(PREDICTION)
        o = json.loads(PARENT.read_bytes())
        b = o["arithmetic"]["root_box"]
        self.assertEqual(cone(normalized_modes(b, b, p)), "outside")
        m = list(map(Q, p["masses"]))
        for t, s in ((0, 1), (Q(1, 2), 1), (Q(54, 100), -1), (2, -1)):
            self.assertEqual(sign(quartic([Box(1), Box(t)], b, m)), s)

    def test_two_clock_obstruction(self):
        from limits import results

        data = results()
        self.assertEqual(data["calibration"]["sufficient_integers"], [1323881641, 1399214596])
        self.assertEqual(data["test"]["outcome"], "common_bound_impossible")
        self.assertTrue(data["obstruction"]["monotone_obstruction"])
        a = data["obstruction"]["larger_radius"]
        b = data["obstruction"]["smaller_radius"]
        self.assertGreater(b["error_ratio_min"], Q("0.0000263"))
        self.assertLess(a["threshold_max"], Q("0.0000204"))
        self.assertGreater(b["cubic_clock_error_min"], 618000)
        self.assertLess(a["cubic_clock_threshold_max"], 510000)
        self.assertFalse(data["observations"]["22-counter"]["winding_established_here"])

    def test_wrong_clock_and_dilation(self):
        from limits import EXAMPLES

        p = EXAMPLES / "14-positive-0"
        with self.assertRaisesRegex(ValueError, "different primitive clock"):
            evaluate(p / "launch.json", p / "proof.json", 22, "positive")
        with self.assertRaises(ValueError):
            evaluate(EXAMPLES / "14-negative-6/launch.json", p / "proof.json", 14, "positive")
        c, h, m, q, v, a, U = self.case
        with self.assertRaisesRegex(ValueError, "endpoint variation"):
            enclose_time(c, h, m, q, v, [-z for z in a], U)

    def test_sample_only(self):
        def fake(model, actual):
            return dict(
                clock_verified_from_stored_events=True,
                energy=-1,
                plan_sha256=PLAN_SHA,
                scale=SCALE,
                launch_linear_modes=[[SCALE] * 2, [0] * 2],
                launch_quartic=residual(Box(actual), Box(model)),
                shift_sign=sign(Box(actual)),
                source_sha256="fixture",
                q=2,
                window="positive",
            )

        row = fake(2, 1)
        self.assertEqual(sample_bounds([row])["sufficient_integers"], [1, 1])
        self.assertEqual(sample_bounds([row, fake(2, 5)])["outcome"], "common_bound_impossible")
        with self.assertRaises(ValueError):
            sample_bounds([dict(row, clock_verified_from_stored_events=False)])


if __name__ == "__main__":
    unittest.main()
