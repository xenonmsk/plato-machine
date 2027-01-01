"""Negative controls for the independent fold verifier."""

import subprocess
import unittest

import verify as v


class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = v.load("records.json")
        cls.z = v.read_launches()

    def mutation(self, name, key):
        raw = self.rows[name].splitlines()
        i = next(i for i, a in enumerate(raw) if a.startswith(key + " "))
        raw[i] = key + " 0 0"
        clone = dict(self.rows)
        clone[name] = "\n".join(raw) + "\n"
        with self.assertRaises(ValueError):
            v.evaluate(clone)

    def test_tube(self):
        self.mutation("g0", "transverse")

    def test_first_variation(self):
        self.mutation("g0", "I1")

    def test_shooting_columns(self):
        self.mutation("l6", "z27")

    def test_cost_inputs(self):
        self.mutation("g0", "in3")

    def test_hessian(self):
        self.mutation("g0", "z24")

    def test_duplicate(self):
        clone = dict(self.rows, c7=self.rows["c6"])
        with self.assertRaises(ValueError):
            v.evaluate(clone)

    def test_regular_intervals(self):
        result = v.evaluate(self.rows)
        self.assertEqual(result, v.load("result.json"))
        gap = v.I(*result["pairs"][2]["gap"])
        self.assertGreater(gap.lo, v.Q("2.0702676853e-43"))
        self.assertLess(gap.hi, v.Q("2.0702676860e-43"))

    @unittest.skipUnless((v.HERE / "build/replay").is_file(), "native build required")
    def test_invalid_endpoints(self):
        for line in ("1 0", "-1 0", "f" * 80 + " 1", "0 " * 9):
            chk = subprocess.run(
                [v.HERE / "build/replay", "center", "168"],
                input=line + "\n",
                text=True,
                capture_output=True,
            )
            self.assertNotEqual(chk.returncode, 0)
            self.assertNotIn("pass", chk.stdout)


if __name__ == "__main__":
    unittest.main()
