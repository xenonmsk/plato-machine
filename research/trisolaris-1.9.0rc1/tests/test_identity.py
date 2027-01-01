"""Exact arithmetic controls for scaling and conditional shooting-root identity."""

import copy
import json
import sys
import unittest
from contextlib import redirect_stdout
from dataclasses import replace
from fractions import Fraction
from importlib import import_module
from io import StringIO
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "verification"
EXAMPLES = ROOT / "examples"
PAIR = EXAMPLES / "validation" / "pair.jsonl"
FIRST = PAIR.parent / "row-1.json"
SECOND = PAIR.parent / "row-2.json"


class RootIdentityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with patch.object(sys, "path", [str(TOOLS), *sys.path]):
            cls.solver = import_module("identity")
        cls.first = cls.solver.local(FIRST, PAIR, 1, 1, False)
        cls.second = cls.solver.local(SECOND, PAIR, 2, 1, False)

    def test_signed_integer_hulls(self):
        bounds = self.solver.scaled_bounds
        self.assertEqual(bounds(0, Fraction(3, 7)), (0, 0))
        self.assertEqual(bounds(-5, Fraction(4, 25)), (-2, -2))
        self.assertEqual(bounds(-2, Fraction(2, 3)), (-2, -1))
        self.assertEqual(bounds(2, Fraction(2, 3)), (1, 2))
        x = 10**145 + 1
        lo, hi = bounds(x, Fraction(2, 3))
        self.assertTrue(3 * lo * lo < 2 * x * x < 3 * hi * hi)
        self.assertEqual(hi - lo, 1)
        self.assertEqual(bounds(-x, Fraction(2, 3)), (-hi, -lo))
        with self.assertRaises(ValueError):
            bounds(2, Fraction(-1, 4))

    def test_scale_all_six_coordinates(self):
        # Synthetic boxes. For lambda = 4, the factors are 4, 1/2 and 8.
        a = [[-15, 16, 20, -24, 14, 40]]
        b = [[-60, 64, 10, -12, 112, 320]]
        one = replace(self.first, energy=-4, posterior=a, error=1, centre=a, radius=2)
        two = replace(self.first, energy=-1, posterior=b, error=1, centre=b, radius=9)
        test = self.solver.decide(one, two)
        self.assertEqual(test["result"], "same")
        forward = test["inclusions"]["first_to_second"]
        self.assertTrue(forward["strict"])
        self.assertEqual(forward["length_scale_num"], "4")
        self.assertEqual(forward["maximum_deviation_upper_num"], "8")
        self.assertEqual(forward["margin_lower_num"], "1")
        self.assertFalse(test["inclusions"]["second_to_first"]["strict"])
        # At exact contact the strict test must fail in both directions.
        contact = replace(two, radius=8)
        self.assertEqual(self.solver.decide(one, contact)["result"], "unresolved")
        with self.assertRaises(ValueError):
            self.solver.inclusion(one, replace(two, energy=0))

    def test_no_identity_from_matching_period_alone(self):
        shifted = copy.deepcopy(self.first)
        shifted.centre[-1][4] += 2 * self.first.radius
        self.assertEqual(self.solver.decide(self.first, shifted)["result"], "unresolved")
        other = replace(
            self.first, centre=self.first.centre[:-1], posterior=self.first.posterior[:-1]
        )
        self.assertEqual(
            self.solver.decide(other, self.first)["reason"], "different_node_counts"
        )

    def test_distinct_even_with_close_periods(self):
        report = self.solver.decide(self.first, self.second)
        self.assertEqual(report["result"], "distinct")
        self.assertGreater(int(report["T_star_gap_lower_num"]) * 10**9, 34 * self.solver.H)
        self.assertGreater(int(report["shape_gap_lower_num"]), 0)
        # Isolate shape separation while allowing the period intervals to overlap.
        orbit = copy.deepcopy(self.second.orbit)
        for phase in orbit["phases"]:
            phase["T_star"] = self.first.orbit["phases"][0]["T_star"]
        result = self.solver.decide(self.first, replace(self.second, orbit=orbit))
        self.assertEqual(result["result"], "distinct")
        self.assertEqual(result["T_star_gap_lower_num"], "0")

    def test_reject_conflicting_evidence(self):
        for other in (
            replace(self.first, orbit=self.second.orbit),
            replace(self.first, word="3"),
        ):
            with self.assertRaisesRegex(ValueError, "contradicts"):
                self.solver.decide(self.first, other)

    def test_match_by_digest_and_replay(self):
        with self.assertRaisesRegex(ValueError, "input match"):
            self.solver.local(FIRST, EXAMPLES / "encounters" / "candidates.jsonl", 1, 1, False)
        out = StringIO()
        args = [
            "identity.py",
            str(PAIR),
            str(FIRST),
            str(SECOND),
            "--other-candidates",
            str(PAIR),
            "--integrate",
        ]
        with (
            patch.object(sys, "argv", args),
            patch.object(self.solver, "certify") as replay,
            redirect_stdout(out),
        ):
            self.solver.main()
        self.assertEqual(replay.call_count, 2)
        d = json.loads(out.getvalue())
        self.assertEqual(d["mode"], "fresh_integration")
        self.assertEqual(d["first"]["input_row"], 1)
        self.assertEqual(d["second"]["input_row"], 2)
        with patch.object(self.solver, "certify", side_effect=ValueError("incomplete")):
            with self.assertRaisesRegex(ValueError, "incomplete"):
                self.solver.local(FIRST, PAIR, 1, 1, True)

    def test_archived_base_and_refined_grids(self):
        with patch.object(self.solver, "check_catalogue") as stored:
            item = self.solver.archived(1, 1, False)
            stored.assert_called_once_with()
        self.assertTrue(self.solver.inclusion(item, item)["strict"])
        self.assertNotEqual(item.centre, item.posterior)
        self.assertEqual(self.solver.decide(self.first, item)["result"], "distinct")
        with self.assertRaises(ValueError):
            self.solver.archived(0, 1, False)


if __name__ == "__main__":
    unittest.main()
