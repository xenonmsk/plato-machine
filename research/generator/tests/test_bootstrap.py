"""Period-free Euler shooting, including independent numerical rejection."""

import argparse
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from unittest.mock import patch

import numpy as np

from trisolaris import ConvergenceError, bootstrap, verify_orbit


class BootstrapTests(unittest.TestCase):
    def test_two_velocity_guesses_without_periods(self):
        # Regression values from rows 1 and 24 of Hristov et al. (2025).
        for vx, vy, peak, horizon, expected in (
            (0.76, 0.40, 1, 100, 14.57173741355),
            (0.64, 0.24, 2, 20, 50.6296294494),
        ):
            with self.subTest(peak=peak):
                seed = bootstrap.correct_seed(vx, vy, max_time=horizon, peak=peak)
                self.assertEqual(set(seed), {"id", "vx", "vy", "T"})
                self.assertLessEqual(seed["T"], 4 * horizon)
                self.assertGreater(abs(seed["vx"] - vx), 0.01)
                report = verify_orbit(seed)
                self.assertTrue(report["passed"], report)
                self.assertEqual(report["closure"], "quarter_brake")
                self.assertFalse(report["warnings"])
                self.assertAlmostEqual(report["T_star"], expected, places=7)

    def test_variation_of_time_and_scale(self):
        def evaluate(x):
            rows, _ = bootstrap._events(x, 100, 1)
            return bootstrap._residual(x, rows[0])

        velocity = np.array([0.79, 0.4])
        jacobian = evaluate(velocity)[1]
        h = 1e-7
        expected = np.column_stack(
            [
                (evaluate(velocity + d)[0] - evaluate(velocity - d)[0]) / (2 * h)
                for d in h * np.eye(2)
            ]
        )
        np.testing.assert_allclose(jacobian, expected, rtol=2e-5, atol=1e-6)

    def test_reject_later_brake(self):
        # A second brake of the same orbit would yield three times the period.
        with self.assertRaises(ConvergenceError):
            bootstrap.correct_seed(0.793282993639679, 0.3970703737707815, max_time=300, peak=2)

    def test_reject_failed_crosscheck_and_warning(self):
        for report in (
            dict(passed=False),
            dict(passed=True, closure="quarter_brake", warnings=["possible_repetition"]),
        ):
            with (
                self.subTest(report=report),
                patch.object(
                    bootstrap.diagnostics, "verify_orbit", return_value=report
                ) as check,
                self.assertRaises(ConvergenceError),
            ):
                try:
                    bootstrap.correct_seed(0.76, 0.4, max_time=100)
                finally:
                    check.assert_called_once()

    def test_input_and_runtime_limits(self):
        for args in (
            dict(max_time=0),
            dict(max_time=np.inf),
            dict(max_time=True),
            dict(max_time=1, peak=0),
            dict(max_time=1, peak=65),
        ):
            with self.subTest(args=args), self.assertRaises(ValueError):
                bootstrap.correct_seed(0.76, 0.4, **args)
        for vx, vy in ((0, 0.4), (0.78, -0.3), (np.nan, 0.4), (0.9, 0.9)):
            with self.subTest(vx=vx, vy=vy), self.assertRaises(ValueError):
                bootstrap.correct_seed(vx, vy, max_time=100)
        with self.assertRaisesRegex(ConvergenceError, "time_limit"):
            bootstrap.correct_seed(0.76, 0.4, max_time=0.5)
        with self.assertRaises(ValueError):
            bootstrap._axis([0.76, 0.75], 2, "vx")

    def test_repeated_root_and_parallel_order(self):
        parser = argparse.ArgumentParser()
        bootstrap.add_command(parser.add_subparsers())
        options = "bootstrap --vx 0.76 0.79 --vy 0.4 --max-time 100 --grid 2 1".split()
        with tempfile.TemporaryDirectory() as directory, redirect_stdout(StringIO()):
            folders = []
            for count in (1, 2):
                folder = Path(directory) / str(count)
                folders.append(folder)
                args = parser.parse_args([*options, "-o", str(folder), "--workers", str(count)])
                self.assertEqual(bootstrap.run(args), 0)
                summary = json.loads((folder / "summary.json").read_text())
                self.assertEqual(summary["attempts"], 2)
                self.assertEqual(summary["retained"], 1)
                self.assertEqual(summary["near_duplicates"], 1)
                seed = json.loads((folder / "seeds.jsonl").read_text())
                lines = (folder / "attempts.jsonl").read_text().splitlines()
                first, second = map(json.loads, lines)
                self.assertEqual(first["seed"], seed)
                self.assertEqual(second["matches"], seed["id"])
                with self.assertRaises(FileExistsError):
                    bootstrap.run(args)
            self.assertEqual(*((f / "seeds.jsonl").read_bytes() for f in folders))


if __name__ == "__main__":
    unittest.main()
