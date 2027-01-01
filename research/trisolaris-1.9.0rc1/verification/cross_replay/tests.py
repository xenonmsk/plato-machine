"""Offline controls for the edge and eccentricity methods."""

import json
import unittest
from copy import deepcopy

from rectangle import cell, check, fit
from replay import B, Q
from study import CASES, ORIGINAL, OUTPUT, PROFILE, RECORD, SOURCE, local, study


def replace(text, key, ball):
    return (
        "\n".join(key + " " + ball if x.startswith(key + " ") else x for x in text.splitlines())
        + "\n"
    )


class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = json.loads(RECORD.read_bytes())
        cls.ref = json.loads(OUTPUT.read_bytes())
        cls.src = json.loads(SOURCE.read_bytes())
        cls.coeff = [fit(CASES[0], cls.src[0], s) for s in (1, -1)]

    def evaluate(self, raw, center=None):
        return local(
            CASES[0],
            center or self.src[0]["local"][0],
            ORIGINAL[0],
            self.coeff,
            0,
            raw,
            self.ref[0]["crossings"][0],
        )

    def test_stored(self):
        result, _ = study(self.rows)
        self.assertEqual(result, self.ref)
        self.assertEqual(sum(d["oriented_cells"] for d in result), 64)
        self.assertEqual(sum(len(d["crossings"]) for d in result), 9)

    def test_no_orientation_swap(self):
        with self.assertRaises(ValueError):
            self.evaluate(self.rows["local"][0][::-1])

    def test_missing_trajectory_guard(self):
        raw = deepcopy(self.rows["local"][0])
        raw[0][0] = replace(raw[0][0], "clear", "0 0 0 0")
        with self.assertRaises(ValueError):
            self.evaluate(raw)

    def test_false_mass_integral(self):
        raw = deepcopy(self.rows["local"][0])
        raw[0][1] = replace(raw[0][1], "action", "1 0 0 0")
        with self.assertRaisesRegex(ValueError, "action mismatch"):
            self.evaluate(raw)

    def test_singular_equations(self):
        raw = deepcopy(self.rows["local"][0])
        for key in ["J00", "J01", "J02", "h0"]:
            raw[0][1] = replace(raw[0][1], key, "0 0 0 0")
        with self.assertRaises(ValueError):
            self.evaluate(raw)

    def test_changed_domain(self):
        raw = self.rows["local"][0]
        center = deepcopy(self.src[0]["local"][0])
        center["center"][2] += 1 << 199
        with self.assertRaisesRegex(ValueError, "outside old tube"):
            self.evaluate(raw, center)

    def test_nesting(self):
        raw = self.rows["local"][0]
        center = deepcopy(self.src[0]["local"][0])
        center["profile"] = PROFILE
        with self.assertRaisesRegex(ValueError, "not nested"):
            self.evaluate(raw, center)

    def test_modified_eccentricity(self):
        data = deepcopy(self.rows["wide"][0])
        case = CASES[0]
        c = self.coeff[0]
        data[0] = replace(data[0], "f1", "1 0 0 0")
        self.assertGreater(check(case, c, cell(case, c, 0, 0), 1, data), 1)

    def test_reduced_fractions(self):
        for report in self.ref:
            crossing = report["crossings"][1]
            lo, hi = map(Q, crossing["other_parameter"])
            a, b = crossing["left"]
            c, d = crossing["right"]
            self.assertEqual(b * c - a * d, 1)
            self.assertLess(Q(a, b), lo)
            self.assertLess(hi, Q(c, d))
            self.assertEqual(crossing["excluded_outer_through"], b + d - 1)
            for k in ("ratio", "mass"):
                x, y = [B(*crossing[p + k + "_derivative"]) for p in ("action_", "squared_")]
                self.assertTrue(x.overlaps(y))


if __name__ == "__main__":
    unittest.main()
