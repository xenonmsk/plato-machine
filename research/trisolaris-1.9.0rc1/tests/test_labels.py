"""Positive and adverse checks on physical syzygy labels and time units."""

import copy
import hashlib
import json
import sys
import tempfile
import unittest
from fractions import Fraction
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "verification"


class LabelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = patch.object(sys, "path", [str(TOOLS), *sys.path])
        path.start()
        cls.addClassCleanup(path.stop)
        cls.tool = import_module("labels")
        cls.orbit = cls.tool.load(ROOT / "data" / "intervals.json")["orbits"][0]

    def test_known_period_and_round_trip(self):
        convert = self.tool.period_bounds
        t = convert(80, 80, "energy", "crossing", 12)
        self.assertEqual(t["lower"], "14.515494772048")
        self.assertEqual(t["upper"], "14.515494772049")
        lo, hi = Fraction(t["lower"]), Fraction(t["upper"])
        self.assertLess(243 * lo**2, 8 * 80**2)
        self.assertGreater(243 * hi**2, 8 * 80**2)
        reverse = convert(lo, hi, "crossing", "energy", 20)
        self.assertLessEqual(Fraction(reverse["lower"]), 80)
        self.assertGreaterEqual(Fraction(reverse["upper"]), 80)

    def test_decimal_input_and_endpoints(self):
        lo = self.tool.decimal_value("1.00000000000000000000000000000000001")
        self.assertGreater(lo, 1)
        hi = lo + Fraction(1, 10**20)
        converted = self.tool.period_bounds(lo, hi, "crossing", "energy", 60)
        self.assertLessEqual(8 * Fraction(converted["lower"]) ** 2, 243 * lo**2)
        self.assertGreaterEqual(8 * Fraction(converted["upper"]) ** 2, 243 * hi**2)

    def test_reject_invalid_conversions(self):
        for args in (
            (80, 80, "T_free", "energy", 10),
            (1, 2, "energy", "energy", 4),
            (1, 2, "energy", "unknown", 6),
            (2, 1, "energy", "crossing", 4),
            (0, 2, "energy", "crossing", 4),
            (0.1, 2, "energy", "crossing", 4),
            (1, 2, "energy", "crossing", -1),
        ):
            with self.subTest(args=args), self.assertRaises(ValueError):
                self.tool.period_bounds(*args)
        for value in ("-1", "0", "NaN", "Inf", "1e100000"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                self.tool.decimal_value(value)

    def test_direction_and_alternating_labels(self):
        self.assertEqual(self.tool.raw_half(["", ""], 1), "3")
        self.assertEqual(self.tool.raw_half(["12"] * 2, 1), "21321")
        self.assertEqual(self.tool.raw_half(["12"] * 4, 2), "2132112312")
        for bad in (["1"], ["1", "4"], ["1", 2], "12"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.tool.raw_half(bad, 1)

    def test_canonical_word_loses_the_first_label(self):
        row = self.orbit
        solution = self.tool.load(ROOT / "data" / "solutions" / (row["id"] + ".json.gz"))
        half = self.tool.raw_half(["12"] * (2 * row["m"]), row["m"])
        self.assertEqual(half.translate(str.maketrans("12", "21")), solution["word"])
        period = self.tool.solution_period(row, solution)

        def check(text):
            return self.tool.check_ends(row["id"], row["phases"], text, period, 16)

        self.assertEqual(check(half)["observed"], "21")
        for bad in (solution["word"], "1" + half[1:], half[:-1] + "2", half[::-1], ""):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                check(bad)

    def test_ambiguous_geometries(self):
        phase = self.orbit["phases"][0]
        self.assertEqual(self.tool.predicted(phase), "2")
        sides = copy.deepcopy(phase["sides_num"])
        sides[0][1] = sides[1][0]
        for change in (
            {"body_order": [True, 2, 3]},
            {"body_order": [2, 2, 1]},
            {"body_order": None},
            {"reflect_y": None},
            {"y": {"lo_num": "0"}},
            {"sides_num": sides},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                self.tool.predicted({**phase, **change})

    def test_five_worked_examples(self):
        request = SimpleNamespace(
            examples=True, packets=None, local=[], details=True, rows=None, places=18
        )
        out = self.tool.report(request)
        self.assertEqual(out["checked_phases"], 10)
        self.assertFalse(out["integrated"])
        self.assertEqual([r["observed"] for r in out["rows"]], ["21", "21", "21", "33", "33"])
        request.local = [tuple(ROOT / "examples" / p for p in self.tool.SOURCES[0])]
        with self.assertRaisesRegex(ValueError, "Repeated local"):
            self.tool.report(request)

    def test_reject_bad_label_despite_matching_digest_and_symmetry(self):
        src, cert = (ROOT / "examples" / p for p in self.tool.SOURCES[0])
        candidate = json.loads(src.read_bytes().splitlines()[0])
        witness = self.tool.load(cert)
        # Keep the palindrome and all geometry. Ensure the local check
        # catches the false terminal label after the input hash is updated.
        text = candidate["syzygy"]
        self.assertEqual(text[0], "2")
        candidate["syzygy"] = witness["syzygy"] = "1" + text[1:-1] + "1"
        data = json.dumps(candidate).encode()
        witness["input_sha256"] = hashlib.sha256(data).hexdigest()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "input.json"
            proof = Path(tmp) / "local.json"
            path.write_bytes(data)
            proof.write_text(json.dumps(witness))
            with self.assertRaisesRegex(ValueError, "expected middle bodies"):
                self.tool.local(path, proof, 18)


if __name__ == "__main__":
    unittest.main()
