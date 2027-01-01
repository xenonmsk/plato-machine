"""Regression checks of Euler inclusion, replay and whole-cell exclusion."""

import json
import subprocess
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

import prove
import region


class Checks(unittest.TestCase):
    def test_analytic_flow(self):
        run = subprocess.run([prove.HERE / "build" / "radial"], text=True, capture_output=True)
        self.assertEqual(run.returncode, 0, run.stderr)

    def test_row_one(self):
        seed = prove.HERE / "seed.json"
        result = prove.prove(seed, profile="short")
        self.assertEqual(result["result"]["linear_stability"], "unstable")
        self.assertTrue(result["result"]["full_period_is_least"])
        a, b = map(Fraction, result["result"]["enclosures"]["trace"])
        self.assertGreater(a, 5_014_491)
        self.assertLess(b, 5_014_493)
        self.assertEqual(result, prove.prove(seed, profile="short"))

    def test_incompatible_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp) / "seed.json"
            for item in (
                '{"vx":1,"vx":0,"vy":0.2,"T":2}',
                '{"vx":0.1,"vy":0.2,"T":1,"masses":[1,1,2]}',
                '{"vx":0.99,"vy":0.1,"T":2}',
            ):
                f.write_text(item)
                with self.assertRaises(ValueError):
                    prove.read(f, 1)
            f.write_text('{"vx":0.1,"vy":0.2,"T":0.01}')
            with self.assertRaisesRegex(ValueError, "inconclusive"):
                prove.prove(f, profile="short")
        with self.assertRaises(ValueError):
            prove.bounds(["0", "-2", "0", "0"])

    def test_cell(self):
        info = region.exclude("0.5", "0.35", 16, "1")
        self.assertEqual(info["status"], "no_simultaneous_rest")
        self.assertGreater(Fraction(info["distance_lower"]), 0)
        with self.assertRaises(ValueError):
            region.exclude("0.01", "0.35", 4, "1")

    def test_cell_containing_the_orbit(self):
        source = json.loads((prove.HERE / "seed.json").read_bytes())
        with self.assertRaisesRegex(ValueError, "inconclusive"):
            region.exclude(source["vx"], source["vy"], 40, "15")


if __name__ == "__main__":
    unittest.main()
