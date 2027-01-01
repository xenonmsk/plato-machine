"""Prospective lock, algebra consistency, rejection tests and negative controls."""

import json
import unittest
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from jet import cubic
from study import (
    HERE,
    TAGS,
    Box,
    forecast,
    grade,
    inputs,
    launch_trial,
    orbit,
    plan,
    ranking,
    sign,
    validate,
)


class Test(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = plan()
        cls.rows = json.loads((HERE / "receipts.json").read_bytes())
        cls.report = json.loads((HERE / "results.json").read_bytes())

    def test_theory_only_design(self):
        grid = ranking()
        self.assertEqual(
            [tuple(row["abc_p_n"]) for row in self.cases], [grid[k][4:9] for k in TAGS]
        )
        self.assertEqual(
            [
                sum(int(q[i]["hit"]) for q in (r["scores"] for r in self.report["cases"]))
                for i in range(9)
            ],
            [1, 2, 4, 5, 7, 8, 8, 8, 8],
        )

    def test_cubic(self):
        E = cubic(Q(7, 12), Q)
        e = E(0, 1)
        self.assertFalse(e * e * e - Q(7, 12))
        self.assertFalse((e + 3) * (e - 2) - e * e - e + 6)

    def test_exact_degenerate_case(self):
        target = self.cases[0]
        self.assertEqual(forecast(target), target["forecasts"])
        self.assertEqual(
            [sign(Box(*map(Q, q))) for q in target["forecasts"]], [-1, -1, -1, -1, 1]
        )

    def test_rehashed_false_witness(self):
        first, second = self.rows[:2]
        raw = chr(10).join(
            "period 1 0 0 0" if x.startswith("period ") else x
            for x in first["raw"].splitlines()
        ) + chr(10)
        fake = orbit.witness("half", first["inputs"], raw)
        case = self.cases[0]
        with self.assertRaises(ValueError):
            validate(case, [fake, second], case["forecasts"])

    def test_swapped_sign_rejected(self):
        c = self.cases[1]
        with self.assertRaises(ValueError):
            validate(c, list(reversed(self.rows[2:4])), c["forecasts"])

    def test_actual_disagreement(self):
        case = self.cases[3]
        r = validate(case, self.rows[6:8], case["forecasts"])
        self.assertEqual(r["direction"], -1)
        self.assertFalse(r["scores"][4]["hit"])
        self.assertEqual(r["scores"][4]["against_six"], "worse")

    def test_unresolved(self):
        with self.assertRaises(ValueError):
            grade([[1, 1]] * 5, Box(-1, 1))
        self.assertEqual(sign(Box(-1, 0)), 0)
        predictions = [[-1, 1]] * 5
        self.assertFalse(grade(predictions, Box(1))[-1]["hit"])

    def test_bad_profile(self):
        for v in ([1, 1, 2, 20, 1], [2, 1, 3, 24, 0], [2, 1, 3, 24, 2], [2, 1, 3, 24, -1]):
            with self.assertRaises(ValueError):
                inputs(dict(abc_p_n=v))

    def test_preserve_unsuccessful_experiment(self):
        with TemporaryDirectory() as root:
            path = Path(root) / "trial"

            def failure(_):
                self.assertTrue((path / "forecast.json").exists())
                raise ValueError("test rejection")

            with (
                patch("study.forecast", return_value=[]),
                patch.object(orbit, "record", side_effect=failure),
            ):
                self.assertEqual(
                    launch_trial([2, 1, 5, 31, 1], False, path)["status"], "unresolved"
                )
                for name in ("positive", "negative"):
                    self.assertIn("test rejection", (path / f"{name}.json").read_text())
                with self.assertRaises(FileExistsError):
                    launch_trial([2, 1, 5, 31, 1], False, path)


if __name__ == "__main__":
    unittest.main()
