"""Check the rational input conversion. The Lean check is separate."""

import hashlib
import json
import unittest
from fractions import Fraction
from pathlib import Path

from resonance import emit, gaps, indices, track

HERE = Path(__file__).resolve().parent


class Tests(unittest.TestCase):
    def test_both_records(self):
        for key, probe in [("S2", None), ("S6", (4, 19))]:
            raw = (HERE.parent / f"normal_form/roots/{key}.json").read_bytes()
            source = (HERE / f"{key}Order.lean").read_text()
            self.assertEqual(emit(raw, probe=probe), source)
            self.assertIn(hashlib.sha256(raw).hexdigest(), source)
            for lo, hi in indices(raw):
                self.assertIn(
                    f"⟨{lo.numerator}, {lo.denominator},\n  {hi.numerator}, {hi.denominator}⟩",
                    source,
                )

    def test_barrier(self):
        raw = (HERE.parent / "normal_form/roots/S6.json").read_bytes()
        scale = 10**27
        a, b = [track(pair, scale, 24) for pair in indices(raw)]
        points = list(gaps(a, b, 24))
        self.assertEqual(len(points), 324)
        self.assertGreater(Fraction(min(points)[0], 2 * scale), Fraction(18, 10**6))
        self.assertGreater(
            Fraction(abs(a[4][0] - b[19][0]) - a[4][1] - b[19][1], 2 * scale),
            Fraction(73, 10000),
        )

    def test_reject_equal_modes_and_exact_resonance(self):
        for z in [[["1/3", "1/3"], ["1/3", "1/3"]], [[-1, -1], ["1/5", "2/5"]]]:
            with self.assertRaisesRegex(ValueError, "Inconclusive"):
                emit(json.dumps(z).encode())

    def test_reject_nonrational_or_ambiguous_input(self):
        for raw in [
            b"[[0.25,0.5],[1,1]]",
            b"[[0,1],[true,true]]",
            b"[[0,1],[2,2]]",
            b"[[1,0],[0,1]]",
            b'{"reciprocal_indices":[],"reciprocal_indices":[[0,1],[1,1]]}',
            b'[["1e2000","1e2001"],[1,1]]',
        ]:
            with self.assertRaises(ValueError):
                indices(raw)

    def test_one_step(self):
        raw = b'[["-2/3","-1/3"],["1/2",1]]'
        self.assertIn("Nonresonant 1", emit(raw, order=1))
        with self.assertRaises(ValueError):
            emit(raw, order=1, probe=(1, 1))


if __name__ == "__main__":
    unittest.main()
