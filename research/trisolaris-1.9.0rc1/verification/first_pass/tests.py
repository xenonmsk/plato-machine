"""Small arithmetic and mutation checks that never launch the solver."""

import unittest
from unittest.mock import patch

from gate import (
    CASES,
    GRID,
    HERE,
    PLAN,
    Box,
    Q,
    S,
    audit,
    evaluate,
    extension,
    inputs,
    parse_native,
    read,
    report,
    run,
)


class FirstPass(unittest.TestCase):
    def test_negative_outcomes(self):
        with patch("gate.subprocess.run", side_effect=AssertionError("unexpected integration")):
            data = run(CASES)
        self.assertEqual(sum(a["answer"]["steps"] for a in data["rows"]), 10229)
        for a in data["rows"]:
            r = a["answer"]
            self.assertEqual(r["rest"]["outcome"], "excluded")
            self.assertFalse(Box(*r["rest"]["interval"]).contains(0))
            t = r["section"]
            self.assertTrue(t["unique"] and t["kinetic"][0] > 0)
            self.assertLess(t["normalized_mark_shift"][1], 0)
            self.assertEqual(t["model_sign"], 1 if a["q"] == 3 else -1)
            self.assertGreater(t["extension"]["pair_distance_floor"], GRID // 3)
            self.assertLess(t["extension"]["dilation_rate_ceiling"], 0)
            self.assertEqual(t["extension"]["normalized_mean_half_width"], "1/32")

    def test_centres_cover_printed_inputs(self):
        for case in read(PLAN)["cases"]:
            q = case["q"]
            (x, y, t, r, dt), n, _, _ = inputs(q)
            self.assertEqual(2 * n, q * case["chi"])
            for j, w in zip(("x", "y"), (x, y), strict=True):
                self.assertLessEqual(
                    abs(Q(case["axis"][0][j]) - Q(w, S)) + Q(1, 2**90), Q(r, S)
                )
            self.assertTrue(0 < dt < t)

    def test_profile_failure(self):
        failures = [dict(unresolved="unresolved: Picard", profile=i) for i in range(2)]
        self.assertEqual(report(8, failures)["rest"]["outcome"], "unresolved")
        for bad in ([], failures[:1], failures[::-1], failures * 2):
            with self.assertRaises(ValueError):
                report(8, bad)
        good = read(HERE / "examples/raw8.json")
        with self.assertRaises(ValueError):
            report(8, good * 2)

    def test_changed_inputs(self):
        raw = read(HERE / "examples/raw8.json")[0]["raw"]
        for key in ("mass2", "x", "dt", "distance", "v0", "s2", "a3"):
            changed = "\n".join(
                key + " 0 0 0 0" if r.startswith(key + " ") else r for r in raw.splitlines()
            )
            with self.assertRaises(ValueError):
                audit(8, changed)
        with self.assertRaises(ValueError):
            audit(3, raw)
        with self.assertRaises(ValueError):
            inputs(12)
        with self.assertRaises(ValueError):
            inputs(3.0)

    def test_incomplete_output(self):
        raw = read(HERE / "examples/raw10.json")[0]["raw"]
        for bad in ("", raw[:-2], raw.replace("U00 ", "U01 "), raw.replace("v1 ", "unknown ")):
            with self.assertRaises(ValueError):
                parse_native(bad)

    def test_no_extrapolation(self):
        position = list(map(Box, (1, 0, 0, 1)))
        velocity = [Box(0)] * 4
        self.assertIsNotNone(extension(position, velocity, Box(3), Q(1, 1000)))
        self.assertIsNone(extension(position, velocity, Box(3), 1))
        self.assertIsNone(extension(position, [Box(10)] * 4, Box(3), Q(1, 1000)))
        self.assertIsNone(extension([Box(0)] * 4, velocity, Box(3), Q(1, 1000)))

    def test_wrong_hash(self):
        with patch("gate.MANIFEST_SHA", "0" * 64):
            with self.assertRaises(ValueError):
                evaluate(10)
        with patch("gate.PLAN_SHA", "0" * 64):
            with self.assertRaises(ValueError):
                inputs(10)


if __name__ == "__main__":
    unittest.main()
