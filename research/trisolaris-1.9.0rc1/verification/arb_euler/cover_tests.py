"""Boundary and completeness tests for a stored spatial proof."""

import copy
import json
import unittest
from pathlib import Path

from cover import review


class CoverageTests(unittest.TestCase):
    def setUp(self):
        self.sample = json.loads(
            (
                Path(__file__).resolve().parents[2] / "atlas" / "controls" / "cover.json"
            ).read_bytes()
        )

    def test_complete(self):
        report = review(self.sample)
        self.assertEqual(report, self.sample["summary"])
        self.assertEqual(report["fraction"], "1")

    def test_missing_or_duplicate(self):
        for leaves in (
            self.sample["leaves"][1:],
            self.sample["leaves"] + [self.sample["leaves"][0]],
        ):
            with self.assertRaises(ValueError):
                review(dict(self.sample, leaves=leaves))

    def test_horizon(self):
        case = copy.deepcopy(self.sample)
        case["leaves"][0]["proof"]["time_through"] = "1/1000"
        with self.assertRaises(ValueError):
            review(case)

    def test_partial(self):
        self.sample["square"]["depth"] = 1
        self.sample["leaves"][1] = dict(
            status="unresolved", reason="test", key=self.sample["leaves"][1]["key"]
        )
        self.assertEqual(review(self.sample)["fraction"], "3/4")


if __name__ == "__main__":
    unittest.main()
