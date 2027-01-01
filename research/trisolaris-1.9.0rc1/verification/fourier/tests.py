"""Negative controls for the continuation proof and checks against direct mass solves."""

import copy
import json
import unittest

from connect import BOXES, HERE, PROFILE, broad, cauchy, covers, local
from formal import DEG, S, mon
from locate import Q, query
from majorants import ORDER, Power
from rouche import leading


class Study(unittest.TestCase):
    def test_convolution(self):
        a = S({(3, 2, -2, 5): Q(2, 7), (4, -3, 2, 1): Q(-5, 49)})
        self.assertEqual(
            a * a.conj(),
            S(
                {
                    (6, 0, -4, 10): Q(4, 49),
                    (7, 5, 0, 6): Q(-10, 343),
                    (7, -5, 0, 6): Q(-10, 343),
                    (8, 0, 4, 2): Q(25, 2401),
                }
            ),
        )
        token = DEG.set(4)
        try:
            self.assertFalse(a * a)
        finally:
            DEG.reset(token)

    def test_bad_leading(self):
        with self.assertRaises(ValueError):
            leading((mon(15),))

    def test_tail(self):
        z = Power(Q(1, 3), 2)
        a = z.inv()
        self.assertEqual(sum(a), Q(3, 2))
        self.assertEqual(a[-1], Q(3, 2) * Q(1, 3) ** (ORDER // 2 + 1))
        self.assertEqual((Power(2, 31) * Power(3, 21))[-1], 6)
        with self.assertRaises(ValueError):
            Power(1, 2).inv()

    def test_missing_rectangle(self):
        self.assertTrue(covers(PROFILE[0], 3, 1, Q("1.989"), Q("2.017"), 217, 218))
        self.assertFalse(covers(PROFILE[0], 3, 1, Q("1.989"), Q("2.017"), 135, 218))
        self.assertFalse(covers(PROFILE[0], 3, 1, Q("1.989"), Q("2.017"), 217, 980))

    def test_bounds(self):
        for b in BOXES:
            self.assertLess(max(broad(b)), 1)
        self.assertGreater(max(broad([64, 1000, 1000, 65, 40, 300])), 1)

    def test_cauchy_mismatch(self):
        obj = json.loads((HERE / "sample/report.json").read_bytes())
        s = json.loads(local.REPORT.read_bytes())["studies"]
        self.assertEqual(cauchy(obj["disks"], s), obj["curves"])
        altered = copy.deepcopy(s)
        altered[0]["local"][0]["q_center"] = "218"
        with self.assertRaises(ValueError):
            cauchy(obj["disks"], altered)
        for k in ("rem", "profile"):
            disks = copy.deepcopy(obj["disks"])
            if k == "rem":
                disks[0]["upper"]["rem"] = 10**10
            else:
                disks[0]["profile"][2] = 160
            with self.assertRaises(ValueError):
                cauchy(disks, s)

    def test_nine_crossings(self):
        rows = json.loads((HERE.parent / "equal_clock/receipts.json").read_bytes())
        self.assertEqual(len(rows), 9)
        for item in rows:
            a, b, p, n = item["receipt"]["inputs"]
            res = query(a, b, p, n)
            lo, hi = map(Q, res["crossing"])
            u, v = map(Q, item["mass"])
            self.assertLessEqual(lo, v)
            self.assertLessEqual(u, hi)

    def test_classification(self):
        for mass, expected in [
            (2, "retrograde shorter"),
            (Q("2.01"), "retrograde longer"),
            (Q("2.003"), "unresolved inside bracket"),
            (3, "unresolved outside rectangle"),
        ]:
            self.assertEqual(query(3, 1, 435, 2, mass)["order"], expected)
        self.assertEqual(query(3, 1, 200, 1)["status"], "unresolved outside rectangles")
        with self.assertRaises(ValueError):
            query(3, 1, 434, 2)


if __name__ == "__main__":
    unittest.main()
