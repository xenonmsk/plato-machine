"""Check score reconstruction, protocol pins and failure handling."""

import copy
import unittest
from decimal import Decimal as D
from decimal import getcontext

from audit import ARCHIVE, FROZEN, pin_imports, review, run_check, signature


class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        getcontext().prec = 100
        cls.data = review.read(ARCHIVE)
        cls.entry = ["cold", "14", "forecast"]
        cls.block = cls.data["runs"][1]

    def test_protocol(self):
        pin_imports(self.data)
        self.assertEqual(signature(self.data["before"]), FROZEN)
        for field, value in (("cap", 41), ("inputs", "0"), ("orders", [])):
            row = dict(self.data["before"])
            row[field] = value
            with self.assertRaises(ValueError):
                pin_imports(dict(self.data, before=row))

    def test_rebuild(self):
        result = run_check(self.block, self.entry)
        self.assertEqual((result["attempts"], len(result["hits"])), (27, 6))
        self.assertEqual(result["clusters"], {"positive": 1, "negative": 3})

    def test_attempts(self):
        for key, value in (
            ("index", 1),
            ("side", "negative"),
            ("proposal", [1, 1]),
            ("cpu", 0.001),
            ("elapsed", False),
            ("in_budget", False),
            ("hit", False),
            ("status", "certified"),
            ("same_word", False),
            ("word", "1"),
            ("zone", "negative"),
            ("residual", "0.1"),
            ("history", []),
        ):
            with self.subTest(key=key):
                bad = copy.deepcopy(self.block)
                bad["trials"][0][key] = value
                with self.assertRaises(ValueError):
                    run_check(bad, self.entry)

    def test_cutoff(self):
        bad = copy.deepcopy(self.block)
        last = bad["trials"][-1]
        self.assertFalse(last["in_budget"])
        last["in_budget"] = True
        with self.assertRaisesRegex(ValueError, "cutoff"):
            run_check(bad, self.entry)

    def test_miss_is_a_miss(self):
        bad = copy.deepcopy(self.block)
        row = next(x for x in bad["trials"] if x["status"] == "unresolved")
        row["hit"] = True
        with self.assertRaises(ValueError):
            run_check(bad, self.entry)

    def test_time_order(self):
        bad = copy.deepcopy(self.block)
        bad["trials"][2]["cpu"] = bad["trials"][1]["cpu"]
        with self.assertRaisesRegex(ValueError, "clock order"):
            run_check(bad, self.entry)

    def test_substituted_shift(self):
        bad = copy.deepcopy(self.block)
        row = bad["trials"][0]
        row["shift"] = str(D(row["shift"]) + D("1e-33"))
        with self.assertRaisesRegex(ValueError, "shift"):
            run_check(bad, self.entry)

    def test_reordered(self):
        bad = copy.deepcopy(self.block)
        bad["trials"].reverse()
        with self.assertRaises(ValueError):
            run_check(bad, self.entry)


if __name__ == "__main__":
    unittest.main()
