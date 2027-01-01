"""One-sided tests of whether a printed row can be near a recorded proposal."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from reach import RADIUS, Nearby, S, analyze, classify, matches, references


class ExposureTests(unittest.TestCase):
    def test_radius_and_slack(self):
        grid = Nearby([(RADIUS - 1, 0)])
        self.assertTrue(grid.includes((2 * RADIUS - 1, 0)))
        self.assertFalse(grid.includes((2 * RADIUS, 0)))
        self.assertTrue(grid.includes((RADIUS + 1, 0)))
        self.assertFalse(grid.includes((2 * RADIUS - 1, 1)))
        self.assertGreater(RADIUS / S, 0.06 + 1.5e-15)

    def test_categories_precedence(self):
        r = Nearby([(0, 0)])
        empty = Nearby([])
        for i, category in enumerate(
            [
                "near_completed_trial",
                "near_pending_trial_only",
                "near_scanned_site_only",
                "near_failed_site_only",
                "outside_logged_sites",
            ]
        ):
            self.assertEqual(classify((0, 0), *([empty] * i + [r] * (4 - i))), category)

    def test_ambiguity_and_misses(self):
        refs = references(b"0.375 0.375 18 38\n0.375 0.375 18 38\n0.1 0.1 20 65\n")
        root = dict(vx="0.375", vy="0.375", T="18", T_star="38")
        self.assertEqual(matches(refs, root), [1, 2])
        proposal = dict(i=8, j=8, level=6)
        rows = [
            dict(kind="cell", data=proposal),
            dict(kind="tile", data=dict(selected=[proposal])),
            dict(kind="result", data=dict(proposal=proposal, status="pass", root=root)),
        ]
        data = analyze(rows, refs, [dict(index=1, confirmed=True)])
        self.assertNotIn("recovered", data["counts"])
        self.assertEqual(data["ambiguous"][0]["possible_rows"], [1, 2])
        self.assertEqual(data["counts"]["outside_logged_sites"], 1)
        one = analyze(rows, refs[:1], [dict(index=1, confirmed=True)])
        self.assertEqual(one["counts"]["recovered"], 1)
        unconfirmed = analyze(rows, refs[:1], [dict(index=1, confirmed=False)])
        self.assertNotIn("recovered", unconfirmed["counts"])

    def test_no_undocumented_data(self):
        for raw in (b"hello world", b"", b"0.8 0.8 20 32", b"0.45 0.1 NA 32"):
            with self.assertRaises((ValueError, ArithmeticError)):
                references(raw)


if __name__ == "__main__":
    unittest.main()
