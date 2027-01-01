"""Arithmetic consistency, adverse mutations and finite sign controls."""

import hashlib
import json
import subprocess
import unittest
from fractions import Fraction as Q

from orbit import HERE, WORKER, inspect, profiles, study, witness


def replace(raw, name, data):
    parts = raw.splitlines()
    i = next(i for i, row in enumerate(parts) if row.startswith(name + " "))
    parts[i] = name + " " + data
    return "\n".join(parts) + "\n"


class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = json.loads((HERE / "receipts.json").read_bytes())
        cls.data = study(cls.rows)

    def test_identity(self):
        self.assertEqual(self.data, json.loads((HERE / "results.json").read_bytes()))
        keys = {tuple(r["masses"] + r["winding_12_13_23"]) for r in self.data["launches"]}
        self.assertEqual(len(keys), 36)
        for record in self.data["launches"]:
            n = record["winding_12_13_23"][1]
            self.assertTrue(all(n * Q(v) > 0 for v in record["angular_momentum"]))
        self.assertTrue(all(r["passed"] for r in self.data["comparisons"]))

    def test_tests_at_adjacent_integers(self):
        self.assertEqual(
            hashlib.sha256((HERE / "forecast-original.txt").read_bytes()).hexdigest(),
            "06f997ec8c03784bceff80702f46948eb34484a2a97bdf8d961079d16bee2ced",
        )
        selected = [r for r in self.data["comparisons"] if r["adjacent"]]
        self.assertEqual(
            [(x["p"], x["observed"]) for x in selected],
            [(217, 1), (218, -1), (2717, 1), (2718, -1), (978, 1), (979, -1)],
        )
        for x in selected:
            self.assertLess(Q(x["period_truncation"][1]), 0)
            for v in x["T_minus_T_plus"]:
                self.assertGreater(Q(v) * x["observed"], 0)

    def test_asymmetric_growth(self):
        for r in self.data["comparisons"]:
            if r["p"] == 32768:
                for key in ("k_plus_over_prediction", "k_minus_over_prediction"):
                    self.assertLess(Q(996, 1000), Q(r[key][0]))
                    self.assertLess(Q(r[key][1]), 1)

    def test_rehashed_corruption(self):
        key = next(profiles())
        for field in (
            "umin",
            "umax",
            "inner",
            "order",
            "remote",
            "period",
            "binding",
            "U1",
            "swap1",
            "swap3",
            "sin",
            "z0",
            "J00",
        ):
            bad = replace(self.rows[0]["raw"], field, "0 0 0 0")
            with self.subTest(field=field), self.assertRaises(ValueError):
                study([witness("half", key, bad), *self.rows[1:]])

    def test_zero_preconditioner(self):
        key = next(profiles())
        raw = self.rows[0]["raw"]
        for j in range(4):
            raw = replace(raw, "C0" + str(j), "0 0 0 0")
        with self.assertRaises(ValueError):
            inspect(raw, key)

    def test_repetition_and_masses(self):
        for key in [
            (0, 1, 2, 64, 1, 112, 88),
            (3, 1, 2, 64, 2, 112, 88),
            (1, 3, 2, 64, 1, 112, 88),
            (3, 1, 2, 64, -1, 112, 88),
        ]:
            with self.assertRaises(ValueError):
                inspect(self.rows[0]["raw"], key)

    @unittest.skipUnless(WORKER.exists(), "native program not built")
    def test_native_rejects_malformed(self):
        for key in [(0, 1, 2, 64, 1), (3, 1, 2, 64, 2), (3, 1, 2, 64, "+1")]:
            task = subprocess.run([WORKER, *map(str, key), "112", "88"], capture_output=True)
            self.assertEqual(task.returncode, 2)
            self.assertNotIn(b"success", task.stdout)


if __name__ == "__main__":
    unittest.main()
