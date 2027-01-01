"""Numerical and failure controls for twist.py. Run from the source root."""

import json
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from twist import _Section, _summary, analyze

from trisolaris._predictor import BETA, THETA, Z
from trisolaris.seeds import _read

FILE = Path(__file__).resolve().parents[1] / "examples" / "seeds.jsonl"
FIRST, OTHER = map(json.loads, FILE.read_text().splitlines())


class TwistChecks(unittest.TestCase):
    def test_two_shifts(self):
        report = analyze(FIRST)
        self.assertEqual(report["status"], "numerical")
        self.assertAlmostEqual(report["spectrum"]["theta"], THETA, delta=1e-10)
        self.assertAlmostEqual(report["beta"] * (2 * np.linalg.norm(Z)) ** 2, BETA, delta=1e-7)
        self.assertEqual(report["maximum_index"], 1)
        self.assertEqual(report["sampled_flights"], 864)
        self.assertLess(report["series"][0][-1]["without_quadratic"], -5)
        json.dumps(report, allow_nan=False)

    def test_concurrent_permutations(self):
        offsets = np.array(
            [[0.0, 0.0, 0.0, 0.0], [1e-7, 0.0, 0.0, 0.0], [0.0, 0.0, -1e-7, 0.0]]
        )

        def run(arg):
            seed, step = arg
            section = _Section(*_read(seed))
            result = section.residuals(offsets[::step])[0][::step]
            np.testing.assert_array_equal(result[0], 0.0)
            return result

        jobs = [(FIRST, 1), (OTHER, -1), (OTHER, 1), (FIRST, -1)]
        with ThreadPoolExecutor(max_workers=2) as pool:
            a, b, c, d = pool.map(run, jobs)
        np.testing.assert_array_equal(a, d)
        np.testing.assert_array_equal(b, c)

    def test_unresolved_estimates(self):
        for change in [1e-4, 1e-4j]:
            values = np.ones((2, 4), dtype=complex)
            values[0, -1] += change
            self.assertIsNone(_summary(values)["beta"])
        self.assertIsNone(_summary(np.zeros((2, 4), dtype=complex))["beta"])

    def test_bad_branch(self):
        s = _Section(*_read(FIRST))
        for offsets in ([[float("nan")] * 4], [[2.0, -2.0, 0.0, 0.0]], [[1.0]], []):
            with self.assertRaises(ValueError):
                s.residuals(offsets)
        with self.assertRaises(ValueError):
            analyze(dict(FIRST, T=FIRST["T"] * 1.0001))
        for opts in (dict(radius=0.0), dict(levels=2), dict(levels=True)):
            with self.assertRaises(ValueError):
                analyze(FIRST, **opts)


if __name__ == "__main__":
    unittest.main()
