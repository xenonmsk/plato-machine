"""Small controls on the parent, clock, typed input and negative ledger."""

import unittest
from copy import deepcopy
from decimal import localcontext

from ledger import archive, check, review
from transfer import (
    HERE,
    LAUNCH,
    PARAMS,
    ROOT,
    configure,
    inputs,
    orbit_markers,
    prediction,
    proof,
    read,
)


class Parent(unittest.TestCase):
    def setUp(self):
        configure()

    def test_input(self):
        r = prediction()
        self.assertEqual(r, read(HERE / "plan.json"))
        self.assertEqual(r["parent"]["word"], "1323123113213231")
        self.assertNotEqual(r["parent"]["word"], 2 * r["parent"]["half_blocks"][0])
        self.assertEqual((r["primary"]["q"], r["primary"]["j"]), (4, 1))
        self.assertEqual((r["secondary"]["q"], r["secondary"]["j"]), (8, 3))
        self.assertLess(r["primary"]["model"][1], 0)
        self.assertEqual(r["chi"], 1)

    def test_invalid_source(self):
        original = read(PARAMS)
        for change in (
            {"mass_order": [8, 15, 12]},
            {"signed_actions": [1, 1]},
            {"step_sum": original["step_sum"] * 2},
            {"source_error_bits": 80},
        ):
            with self.assertRaises(ValueError):
                inputs(dict(original, **change))

    def test_wrong_section(self):
        r = proof.inspect(LAUNCH, read(ROOT))
        with self.assertRaises(ValueError):
            orbit_markers(r, 2)
        bad = deepcopy(r)
        lines = bad["event_log"].splitlines()
        lines.remove(next(s for s in lines if s.startswith("event_area ")))
        bad["event_log"] = "\n".join(lines) + "\n"
        with self.assertRaises(ValueError):
            orbit_markers(bad, 1)

    def test_post_trial(self):
        from followup import audit

        report = audit(HERE / "post")
        self.assertEqual(report["first_mode"]["winding"], 3)
        self.assertEqual(report["first_mode"]["chambers"], [-1, 1])
        self.assertEqual(report["second_mode"]["chambers"], [0, 0])
        self.assertEqual(report["second_mode"]["winding"], 2)
        self.assertEqual(len(report["events"]["crossings"]), 128)
        self.assertEqual(report["spectrum"], "unstable")
        self.assertLess(report["shift"][1], 0)

    def test_ledger(self):
        records = check()
        self.assertEqual(
            [r["counts"]["converged outside window"] for r in records], [2, 8, 1, 4]
        )
        plan = read(HERE / "plan.json")
        with localcontext() as ctx:
            ctx.prec = 100
            records = archive()
            records["runs"][0]["trials"].pop()
            with self.assertRaises(ValueError):
                review(plan, records)
            records = archive()
            records["runs"][1]["trials"][0]["distance"] = 0
            with self.assertRaises(ValueError):
                review(plan, records)


if __name__ == "__main__":
    unittest.main()
