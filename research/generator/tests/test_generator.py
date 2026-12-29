"""Regression checks for numerical shooting and the public command line."""

import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from trisolaris import generate
from trisolaris._native import ConvergenceError, flow
from trisolaris._predictor import ENERGY, cubic
from trisolaris.cli import main


class GeneratorTests(unittest.TestCase):
    def test_input_guards(self):
        for args in ((18, 10), (9, 6), (0, 1), (34.5, 19)):
            with self.subTest(args=args), self.assertRaises(ValueError):
                generate(*args)
        with self.assertRaises(ValueError):
            generate(9, 5, workers=0)
        with self.assertRaises(ConvergenceError):
            flow(np.array([[1.0, -1.0, 0.0, 0.0]]), ENERGY, 1)

    def test_variational_equations(self):
        # Central differences include the variation in the event time.
        x = cubic(34, 19)[0:1]
        result = flow(x, ENERGY, 1)
        delta = 1e-7
        offsets = delta * np.eye(4)
        perturbed = flow(np.vstack((x + offsets, x - offsets)), ENERGY, 1)
        derivative = (perturbed[:4, :, :4] - perturbed[4:, :, :4]) / (2 * delta)
        np.testing.assert_allclose(
            result[0, :, 4:20].reshape(2, 4, 4),
            derivative.transpose(1, 2, 0),
            rtol=2e-5,
            atol=1e-6,
        )

    def test_first_brake_from_full_cartesian_flow(self):
        record = generate(34, 19, workers=2)
        self.assertEqual(record["status"], "numerical")
        self.assertAlmostEqual(float(record["Ts"]), 495.4394067770946, places=7)
        a, b, u, v, time, _ = record["arcs"][0]
        w = -(2 * a + b) * v / (a + 2 * b)
        potential = 1 / (b - a) - 1 / (2 * a + b) + 1 / (a + 2 * b)
        x = (
            np.sqrt(4 * (ENERGY + potential) - 3 * u * u - 4 * (v * v + v * w + w * w)) - u
        ) / 2
        initial = [a, b, -a - b, u + 1j * v, x + 1j * w, -u - x - 1j * (v + w)]

        def rhs(_, state):
            q = state[:3]
            differences = q[None, :] - q[:, None]
            distances = abs(differences)
            np.fill_diagonal(distances, 1)
            return np.r_[state[3:], (differences / distances**3).sum(axis=1)]

        result = solve_ivp(rhs, (0.0, time), initial, method="DOP853", rtol=3e-14, atol=1e-15)
        self.assertTrue(result.success)
        q = np.asarray(record["q0"], dtype=float)
        np.testing.assert_allclose(
            result.y[:3, -1], q[:, 0] + 1j * q[:, 1], atol=2e-8, rtol=0.0
        )
        self.assertLess(abs(result.y[3:, -1]).max(), 1e-8)

    def test_search_and_new_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "orbits.jsonl"
            args = ["search", "--max-m", "34", "--limit", "2", "-o", str(path)]
            self.assertEqual(main(args), 0)
            text = path.read_text()
            rows = [json.loads(line) for line in text.splitlines()]
            self.assertEqual([x["id"] for x in rows], ["9_5_1", "34_19_1"])
            self.assertAlmostEqual(float(rows[0]["Ts"]), 131.1472478958974, places=7)
            self.assertEqual(len(rows[0]["arcs"]), 9)
            self.assertEqual(len(rows[0]["syzygy"]), 90)
            with redirect_stderr(StringIO()):
                self.assertEqual(main(args), 1)
            self.assertEqual(path.read_text(), text)

    def test_ordered_generation(self):
        row = generate(34, 19, ordered=True)
        self.assertEqual(row["id"], "34_19_1")
        self.assertEqual(row["diagnostics"]["earlier_solutions"], 1)
        with self.assertRaises(ValueError):
            generate(34, 19, ordered="false")
        with redirect_stderr(StringIO()):
            self.assertEqual(main(["generate", "5", "2", "--seed", "bad", "--ordered"]), 1)

    def test_no_solution(self):
        output = StringIO()
        with redirect_stderr(StringIO()), redirect_stdout(output):
            self.assertEqual(main(["search", "--max-m", "8"]), 1)
        self.assertEqual(output.getvalue(), "")


if __name__ == "__main__":
    unittest.main()
