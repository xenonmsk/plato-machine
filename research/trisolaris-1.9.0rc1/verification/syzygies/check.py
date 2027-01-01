"""Small regression tests. Pass --native to integrate two release cells."""

import sys
import unittest
from copy import deepcopy

from cells import arguments, compute, inspect, interval, require

from atlas import NAMES, Q, branches, cases, exponent

NATIVE = "--native" in sys.argv
if NATIVE:
    sys.argv.remove("--native")


class Tests(unittest.TestCase):
    def setUp(self):
        self.inputs = {item["id"]: item["input"] for item in cases()}

    def test_cases(self):
        self.assertEqual(set(self.inputs), set(NAMES))
        for key in ("x", "y"):
            for value in ("0.1e+999", "nan", "[3 +/- 2]", "1 2", "3/4"):
                with self.assertRaises(ValueError):
                    arguments({**self.inputs["A1"], key: value})
        with self.assertRaises(ValueError):
            arguments({**self.inputs["B111"], "masses": ["2", "3", "0"]})
        with self.assertRaises(ValueError):
            arguments({**self.inputs["A1"], "bits": True})

    def test_bounds(self):
        a, b = exponent((Q(2), Q(2)), (Q(1), Q(1)))
        self.assertLessEqual(a, 1250000)
        self.assertGreaterEqual(b, 1250000)
        self.assertLessEqual(b - a, 2)

    def test_permutation_limit(self):
        # A single orbit or its relabellings do not suffice.
        with self.assertRaises(ValueError):
            branches({"A1": "3333"})
        with self.assertRaises(ValueError):
            branches({"B123": "132"})

    @unittest.skipUnless(NATIVE, "requires built Arb kernel")
    def test_reversal_and_invalid_claims(self):
        spec = {**self.inputs["A7"], "length": 2}
        row = compute(spec)
        other = compute({**spec, "x": "-" + spec["x"], "profile": 1, "step": "0.051"})
        self.assertEqual((inspect(row), inspect(other)), ("32", "31"))
        for e, v in zip(row["events"], other["events"]):
            for k in ("time", "I"):
                a, b = interval(e[k])
                c, d = interval(v[k])
                require(max(a, c) <= min(b, d), "Reflection check failed")
        for key, value in (
            ("middle", 2),
            ("slope", ["0", "1"]),
            ("I", ["2", "1"]),
            ("time", ["-1", "0"]),
        ):
            altered = deepcopy(row)
            altered["events"][0][key] = value
            with self.assertRaises(ValueError):
                inspect(altered)


if __name__ == "__main__":
    unittest.main()
