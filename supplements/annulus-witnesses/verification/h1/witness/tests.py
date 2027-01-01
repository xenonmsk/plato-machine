"""Boundary, symmetry and input controls for the comparative witnesses."""

import unittest
from fractions import Fraction as Q

import verify as v


class Witness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.eight, cls.other = v.report()
        cls.raw = (v.HERE / "records/fourteen.txt").read_text()

    def test_signed_cycles(self):
        for row in (self.eight, self.other):
            events = row["events"]
            self.assertEqual(len(row["word"]), len(events))
            for i, a in enumerate(events):
                self.assertEqual(int(row["word"][i]), a["middle"])
                self.assertLess(
                    a["area_rate_minus_one"][0] * events[i - 1]["area_rate_minus_one"][0], 0
                )
                if i:
                    self.assertLess(events[i - 1]["time_minus_one"][1], a["time_minus_one"][0])
            self.assertLess(events[-1]["time_minus_one"][1], row["least_relative_period"][0])
        self.assertEqual(self.eight["word"], "213213")
        self.assertEqual(self.other["word"], "21231232321321")
        self.assertEqual(
            self.other["cyclic_defects_zero_based"], dict(ii=[], iji=[0, 5, 6, 7, 12, 13])
        )

    def test_foreign_bounds(self):
        self.assertLess(Q(self.eight["kappa"][1], v.SCALE), Q("0.031"))
        lo, hi = (Q(t, v.SCALE) for t in self.other["kappa"])
        self.assertLess(Q("0.500"), lo)
        self.assertLess(hi, Q("0.501"))
        self.assertGreater(lo, Q("0.1"))
        self.assertFalse(self.other["inertial_closure_at_this_period"])
        self.assertFalse(self.other["section"]["launch_in_H1_section"])
        self.assertEqual(self.other["winding_relative_to_principal"], [1] * 3)

    def test_boundary_start(self):
        x = self.eight["section"]
        self.assertTrue(x["launch_in_H1_section"])
        self.assertEqual(x["alpha"], [0, 0])
        self.assertEqual(x["lambda_interval"], [v.SCALE // 2] * 2)
        for key, a, b in (
            ("U", Q("20/11") + Q("40/99") / 4, Q("20/11") + 3 * Q("40/99") / 8),
            ("beta", Q("0.6"), Q("0.8")),
        ):
            lo, hi = x[key]
            self.assertTrue(a < Q(lo, v.SCALE) <= Q(hi, v.SCALE) < b)
        self.assertTrue(self.eight["inertial_closure_at_this_period"])

    def test_corrupted_word(self):
        for corrupt in (
            self.raw.replace("event 1 ", "event 2 ", 1),
            self.raw.replace("column3 ", "column5 ", 1),
            self.raw.replace("end_of_record", ""),
        ):
            with self.assertRaises(ValueError):
                v.audit("fourteen", corrupt)

    def test_invalid_claims(self):
        for key in ("bounds", "column1", "angles"):
            rows = self.raw.splitlines()
            j = next(i for i, line in enumerate(rows) if line.startswith(key + " "))
            rows[j] = key + " 0" * (len(rows[j].split()) - 1)
            with self.assertRaises((ValueError, ZeroDivisionError)):
                v.audit("fourteen", "\n".join(rows) + "\n")

    def test_inertial_obstruction(self):
        record = self.other["return_obstruction"]
        lo, hi = map(Q, record["absolute_principal_turns"])
        L, R = map(Q, record["strict_farey_bracket"])
        self.assertTrue(L < lo < hi < R)
        self.assertEqual(L.denominator * R.numerator - L.numerator * R.denominator, 1)
        self.assertEqual(L.denominator + R.denominator, record["minimum_inertial_multiple"])
        self.assertGreater(record["minimum_inertial_multiple"], 250000000000)
        # A true half turn has order two, a negative control for the lower bound.
        self.assertEqual(v.rotation_obstruction(-v.B.pi())["minimum_inertial_multiple"], 2)
        with self.assertRaises(ValueError):
            v.rotation_obstruction(v.B(0))

    def test_cyclic_seam(self):
        self.assertEqual(v.cyclic_reduce("11232311"), "2323")
        self.assertEqual(v.cyclic_reduce("123321"), "")
        self.assertEqual(v.cyclic_reduce("1231"), "23")
        self.assertEqual(v.pattern("1231")["ii"], [3])
        self.assertIn(4, v.pattern("12312")["iji"])


if __name__ == "__main__":
    unittest.main()
