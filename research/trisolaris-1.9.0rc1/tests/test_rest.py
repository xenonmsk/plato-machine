"""Physical and numerical controls for searches starting from a rest triangle."""

import json
import tempfile
import unittest
from contextlib import redirect_stderr
from io import StringIO
from pathlib import Path

import numpy as np

from trisolaris import ConvergenceError, rest, verify_orbit


class TriangleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Approximate row 1 in the 2025 symmetric free-fall table.
        cls.seed = rest.solve(0.0027, 0.4205)

    def test_known_asymmetric_start(self):
        # Perturbed 2024 free-fall row 17. Both stop triangles differ.
        row = rest.solve(0.025745, 0.334836)
        self.assertEqual(row["status"], "numerical")
        self.assertAlmostEqual(float(row["release"]["T"]), 2.223229766902961, places=10)
        self.assertAlmostEqual(row["T_star"], 20.0097090732338, places=9)
        self.assertEqual(row["half_word"], "3212313")
        self.assertGreater(max(abs(a - b) for a, b in zip(*row["shapes"])), 0.2)
        self.assertLess(row["checks"]["velocity_return"], 1e-9)
        self.assertTrue(verify_orbit(row["release"])["passed"])

    def test_unequal_masses(self):
        trial = rest.solve(0.0027, 0.4205, masses=[1, 1.001, 0.998])
        point = trial["release"]
        self.assertAlmostEqual(float(point["T"]), 1.781731144833604, places=10)
        self.assertNotEqual(point["masses"], [1, 1, 1])
        independent = rest.cartesian(point)
        self.assertEqual(independent["status"], "numerical", independent)
        self.assertLess(independent["velocity_return"], 1e-7)
        self.assertLess(independent["momentum_drift"], 1e-8)
        self.assertEqual(trial["half_word"], rest.recheck(point)["half_word"])
        self.assertRaises(ConvergenceError, rest.recheck, dict(point, masses=[1, 1, 1]))

    def test_derivative_on_moving_section(self):
        mass = np.array([1, 1.001, 0.998])
        p = rest._shape(0.0027, 0.4205)

        def sample(q):
            rows, err, _ = rest._flight(q, mass, 1, 1.2, compensated=True)
            self.assertEqual(err, "")
            return rows[0]

        actual = sample(p)[18:30].reshape(6, 2)
        h = 1e-9
        expect = np.column_stack(
            [(sample(p + d)[12:18] - sample(p - d)[12:18]) / (2 * h) for d in h * np.eye(4)[:2]]
        )
        np.testing.assert_allclose(actual, expect, rtol=2e-6, atol=1e-6)

    def test_frame_covariance(self):
        # Reflection, rotation, shift and a fourfold dilation.
        original = [[3.0, -3.0], [3.0, 1.0], [3.0 + 4 * 0.4205, -1.0 + 4 * 0.0027]]
        out = rest.solve_triangle(original, max_time=12)
        frame = out["physical_frame"]
        self.assertTrue(frame["reflected"])
        self.assertAlmostEqual(frame["T"], 8 * float(self.seed["release"]["T"]), places=10)
        self.assertEqual(frame["q0"][:2], original[:2])
        for p, q in zip(frame["q_stop"], self.seed["opposite"]):
            np.testing.assert_allclose(p, [3 + 4 * q[1], -1 + 4 * q[0]], atol=1e-9, rtol=0)

    def test_fixed_release_guards(self):
        point = self.seed["release"]
        self.assertEqual(rest.recheck(point)["status"], "numerical")
        changed = dict(point, T=1.01 * float(point["T"]))
        self.assertRaises(ConvergenceError, rest.recheck, changed)
        self.assertEqual(rest.cartesian(changed)["status"], "inconclusive")
        repeated = dict(point, T=2 * float(point["T"]))
        self.assertRaisesRegex(
            ConvergenceError, "earlier_brake", rest.recheck, repeated, peak=2
        )

    def test_adaptive_grid(self):
        scan = rest.scan([0.0025, 0.0029, 0.4203, 0.4207], cells=2, levels=1, budget=2)
        self.assertEqual([a["status"] for a in scan["attempts"]], ["retained", "repeat"])
        self.assertEqual(len(scan["retained"]), 1)
        self.assertGreater(scan["passes"][1]["sites"], scan["passes"][0]["sites"])
        self.assertLess(scan["passes"][1]["sites"], 25)
        self.assertAlmostEqual(scan["retained"][0]["T_star"], self.seed["T_star"], places=10)

    def test_unresolved_mesh(self):
        empty = rest.scan([0, 0.1, 0.4, 0.5], cells=1, levels=0, max_time=0.001)
        self.assertEqual(empty["scan_issues"], {"time_limit": 4})
        self.assertEqual(empty["retained"], [])
        self.assertRaisesRegex(
            ConvergenceError, "time_limit", rest.solve, 0.04, 0.44, max_time=0.001
        )

    def test_masses_and_budget(self):
        start = self.seed["release"]
        path = rest.continue_masses(start, [1.0, 1.001, 0.998], steps=1, budget=2)
        self.assertEqual(path["reached"], 1)
        self.assertEqual(path["path"][-1]["result"]["release"]["masses"], [1, 1.001, 0.998])
        miss = rest.continue_masses(start, [1.0, 1.001, 0.998], steps=3, budget=1)
        self.assertEqual(miss["status"], "inconclusive")
        self.assertLess(miss["reached"], 1)

    def test_bad_data(self):
        for masses in ([0, 1, 1], [1, -1, 2], [1, 1], [1, 0.75, True], [1, np.nan, 1]):
            self.assertRaises(ValueError, rest.solve, 0.0027, 0.4205, masses=masses)
        for point in ((0.5, 1e-8), (0.2, 0), (0.1, -1), (0.1, float("inf"))):
            self.assertRaises(ValueError, rest.solve, *point)
        for q in ([[0, 0], [0, 0], [1, 1]], [[0, 0], [1, 0], [2, 0]]):
            self.assertRaises(ValueError, rest.solve_triangle, q)
        self.assertRaises(ValueError, rest.recheck, dict(self.seed["release"], mass=1))
        self.assertRaises(ValueError, rest.scan, [0, 1, 1, 0])
        self.assertRaises(ValueError, rest.solve, 0.2, 0.4, peak=False)
        self.assertRaises(ValueError, rest.recheck, dict(self.seed["release"], G=2))

    def test_cli(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "result.json"
            cmd = ["solve", "--point", ".0027", ".4205", "--release-only", "-o", str(out)]
            self.assertEqual(rest.main(cmd), 0)
            self.assertEqual(set(json.loads(out.read_text())), {"x", "y", "T", "G", "masses"})
            saved = out.read_bytes()
            with redirect_stderr(StringIO()):
                self.assertRaises(SystemExit, rest.main, cmd)
            self.assertEqual(saved, out.read_bytes())
            bad = out.parent / "bad.json"
            bad.write_text('{"x":0.1,"x":0.2,"y":0.2,"T":1}')
            with redirect_stderr(StringIO()):
                self.assertRaises(SystemExit, rest.main, ["check", str(bad)])


if __name__ == "__main__":
    unittest.main()
