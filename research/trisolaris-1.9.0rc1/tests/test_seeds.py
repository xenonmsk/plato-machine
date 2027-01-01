"""Numerical regression tests on published Euler half-twists."""

import json
import math
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from trisolaris._native import seed_flow
from trisolaris._predictor import BETA, THETA, Z
from trisolaris.seeds import analyze_seed, generate_from_seed

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
FIRST, OTHER = map(json.loads, (EXAMPLES / "seeds.jsonl").read_text().splitlines())


class SeedTests(unittest.TestCase):
    def test_malformed_seed(self):
        for update in (
            {"vx": 0},
            {"vy": False},
            {"vx": float("nan")},
            {"vy": "inf"},
            {"T": -10},
            {"T": None},
            {"vx": 1},
            {"vy": 0},
            {"masses": [1, 1, 2]},
            {"masses": [1, True, 1]},
            {"q0": []},
            {"id": []},
        ):
            with self.subTest(update=update):
                seed = dict(OTHER, **update)
                report = analyze_seed(seed)
                self.assertFalse(report["eligible"])
                self.assertTrue(report["reasons"])
                json.dumps(report, allow_nan=False)
                with self.assertRaises(ValueError):
                    generate_from_seed(seed, 5, 2)

    def test_period_and_seed_identity(self):
        wrong = dict(OTHER, T=OTHER["T"] * 1.001)
        self.assertFalse(analyze_seed(wrong)["eligible"])
        with self.assertRaises(ValueError):
            generate_from_seed(wrong, 5, 2)
        with self.assertRaises(ValueError):
            generate_from_seed(FIRST, 5, 2)
        for m, ell, sign in [(2, 1, 1), (10, 4, 1), (5, 2, 0), (5, 2, True)]:
            with self.subTest(m=m, ell=ell, sign=sign), self.assertRaises(ValueError):
                generate_from_seed(OTHER, m, ell, sign=sign)

    def test_two_spectra(self):
        first = analyze_seed(FIRST)
        other = analyze_seed(OTHER)
        self.assertTrue(first["eligible"], first)
        self.assertTrue(other["eligible"], other)
        self.assertAlmostEqual(first["theta"], THETA, delta=1e-7)
        # The old predictor uses 2 Re(z Z) and the new one uses Re(z v), ||v||=1.
        self.assertAlmostEqual(first["beta"], BETA / (2 * np.linalg.norm(Z)) ** 2, delta=2e-4)
        self.assertAlmostEqual(other["ratio"], 0.396177, delta=1e-5)
        self.assertAlmostEqual(other["beta"], 18.65, delta=0.5)
        self.assertEqual(other["quarter_syzygy"], "1232312312")
        for report in first, other:
            json.dumps(report, allow_nan=False)
            self.assertLess(report["beta_relative_change"], 0.15)
            self.assertEqual(len(report["eigenvalues"]), 4)
            self.assertEqual(len(report["beta_samples"]), 2)

    def test_compensated_flights(self):
        # Row 60 of the Sofia Euler table. Close approaches amplify roundoff
        # enough to spoil the reciprocal multipliers in a binary64 flight.
        seed = dict(vx=0.6142014193337977, vy=0.16711269129118184, T=41.11308705246359)
        report = analyze_seed(seed, workers=3)
        self.assertTrue(report["eligible"], report)
        self.assertAlmostEqual(report["ratio"], 0.785456, delta=1e-5)
        self.assertAlmostEqual(report["beta"], -13.74, delta=0.1)
        self.assertLess(report["reciprocity_error"], 0.01)
        self.assertLess(report["graph_relative_change"], 0.15)
        self.assertLess(report["beta_relative_change"], 0.15)
        self.assertEqual(report["quarter_syzygy"], "1233121313")
        candidate = generate_from_seed(seed, 9, 7, workers=3)
        self.assertEqual(candidate["status"], "numerical")
        self.assertAlmostEqual(float(candidate["Ts"]), 538.664842, delta=1e-5)
        self.assertEqual(len(candidate["syzygy"]), 378)
        self.assertLess(candidate["diagnostics"]["shape_residual"], 2e-9)

    def test_compensation_preserves_time_gate(self):
        seed = dict(OTHER, T=OTHER["T"] * (1 + 5e-7))
        report = analyze_seed(seed)
        self.assertFalse(report["eligible"])
        self.assertTrue(report["compensated"])
        self.assertGreater(report["relative_time_error"], 1e-8)
        self.assertIn("quarter-period", report["reasons"][0])

    def test_cache_is_not_user_mutable(self):
        report = analyze_seed(OTHER)
        report["reasons"].append("test")
        report["eigenvalues"].clear()
        self.assertEqual(analyze_seed(OTHER)["reasons"], [])
        self.assertEqual(len(analyze_seed(OTHER)["eigenvalues"]), 4)

    def test_time_gates_are_thread_local(self):
        def quarter(seed):
            x, y, t = seed["vx"], seed["vy"], seed["T"] / 4
            energy = 3 * (x * x + y * y) - 2.5
            knots = np.tile([-1.0, 1.0, x, y], (3, 1))
            chart, words = seed_flow(knots, energy, 1, t)
            np.testing.assert_allclose(chart[:, :, 20], t, rtol=1e-8)
            self.assertTrue((words[:, 0] == words[:, 1]).all())

        with ThreadPoolExecutor(max_workers=2) as pool:
            list(pool.map(quarter, [FIRST, OTHER] * 2))

    def test_long_words_and_both_signs(self):
        shapes = []
        for sign in (1, -1):
            candidate = generate_from_seed(OTHER, 5, 2, sign=sign)
            json.dumps(candidate, allow_nan=False)
            self.assertEqual(candidate["status"], "numerical")
            self.assertEqual(candidate["seed"]["vx"], OTHER["vx"])
            self.assertEqual(candidate["sign"], sign)
            self.assertEqual(len(candidate["arcs"]), 5)
            self.assertAlmostEqual(float(candidate["Ts"]), 303.5437, delta=1e-5)
            self.assertLess(candidate["diagnostics"]["shape_residual"], 2e-9)
            word = candidate["syzygy"]
            self.assertEqual(len(word), 210)
            self.assertEqual(word, word[::-1])
            q = np.asarray(candidate["q0"], dtype=float)
            sides = sorted(math.dist(a, b) for a, b in zip(q, np.roll(q, 1, axis=0)))
            shapes.append(sides[1] / sides[2])
        # A period-only filter would have merged these numerical candidates.
        self.assertGreater(abs(shapes[1] - shapes[0]), 0.003)

    def test_continuation_to_large_amplitude(self):
        candidate = generate_from_seed(FIRST, 9, 5, workers=2)
        self.assertAlmostEqual(float(candidate["Ts"]), 131.14724790, delta=1e-6)
        self.assertLess(candidate["diagnostics"]["relative_template_error"], 0.05)
        for n, k in candidate["diagnostics"]["continuation"]:
            self.assertEqual(9 * k - 5 * n, 1)


if __name__ == "__main__":
    unittest.main()
