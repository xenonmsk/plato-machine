"""Negative controls at the boundary between dynamics and the S2 scorecard."""

import copy
import unittest
from fractions import Fraction as Q

from verify import (
    DATA,
    HERE,
    PLAN,
    SOURCE,
    agree,
    as_box,
    digest,
    events,
    pair,
    proof,
    read,
    source_check,
    validate_word,
)


class Controls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.results = read(HERE / "observations.json")
        cls.d = DATA / "14-positive-0"
        cls.record = read(cls.d / "proof.json")
        cls.e = events.check(cls.record["event_log"], cls.record)

    def test_seed(self):
        self.assertEqual(digest(PLAN), SOURCE)
        self.assertEqual(source_check()["table"][0]["negative"]["k"], [9, 3])

    def test_reflection(self):
        altered = copy.deepcopy(self.e)
        altered["marks"][1]["orientation"] = 1
        with self.assertRaises(ValueError):
            validate_word(altered, 14)
        with self.assertRaises(ValueError):
            events.winding(altered)

    def test_masses(self):
        p = copy.deepcopy(self.record)
        p["release"]["masses"].reverse()
        with self.assertRaises(ValueError):
            events.check(p["event_log"], p)

    def test_wrong_time(self):
        with self.assertRaises(ValueError):
            validate_word(dict(self.e, chi=2), 14)
        with self.assertRaises(ValueError):
            validate_word(self.e, 7)

    def test_lost_event(self):
        with self.assertRaises(ValueError):
            validate_word(dict(self.e, syzygies=self.e["syzygies"][1:]), 14)

    def test_lost_node(self):
        altered = copy.deepcopy(self.record)
        text = altered["approach_log"]
        altered["approach_log"] = "".join(
            x for x in text.splitlines(keepends=True) if not x.startswith("approach_node 1 ")
        )
        self.assertNotEqual(text, altered["approach_log"])
        with self.assertRaises(ValueError):
            proof.framing(altered, altered["event_log"], altered["approach_log"], "all")

    def test_source(self):
        with self.assertRaises(ValueError):
            proof.inspect(self.d / "launch.json", dict(self.record, input_sha256="0" * 64))

    def test_discrete_winding(self):
        self.assertEqual(events.winding(self.e)["winding"], [9, 2])
        a = self.results["cases"]["14-negative-6"]
        self.assertEqual(a["winding_gcd"], 2)
        self.assertEqual(a["q"], 14)
        with self.assertRaises(ValueError):
            agree(a, dict(a, winding=[9, 3]))

    def test_sign(self):
        a, b = [self.results["cases"][k] for k in ("14-positive-0", "14-negative-6")]
        self.assertTrue(pair(a, b)["distinct_by_geometry"])
        with self.assertRaises(ValueError):
            pair(a, dict(b, shift=[-1, 1]))

    def test_thresholds(self):
        scale = self.results["shift_scale"]
        cases = self.results["cases"]
        for k, m in [("14-positive-0", 5963648427), ("14-negative-6", -4513611128)]:
            actual = as_box(cases[k]["shift"], scale)
            if m < 0:
                actual = -actual
            self.assertTrue(0 < actual.lo <= actual.hi < 2 * Q(abs(m), 10**18))
        self.assertTrue(cases["probe-223"]["matched"]["winding"])
        self.assertFalse(cases["probe-223"]["matched"]["sign"])


class HoldoutControls(unittest.TestCase):
    def test_brake_swap(self):
        from axis import score

        p = read(HERE / "axis-plan.json")
        r = Q(67, 10**6)
        point = [((0, 0), (r, r)), ((0, 0), (-r, -r))]
        d = -Q(65, 10**12)
        baseline = score(p, (d, d), point)
        self.assertTrue(baseline["both"] and baseline["inside"])
        self.assertEqual(baseline, score(p, (d, d), point[::-1]))
        self.assertFalse(score(p, (d, d), [point[0], point[0]])["both"])
        self.assertEqual(score(p, (d, 0), point)["sign"], "unresolved")

    def test_identity(self):
        from score import same_solution

        a = read(HERE / "holdout/ordinary/proof.json")
        b = read(HERE / "holdout/axis/proof.json")
        same_solution(a, b)
        b["arithmetic"]["posterior_radius"] = "1"
        with self.assertRaises(ValueError):
            same_solution(a, b)


if __name__ == "__main__":
    unittest.main()
