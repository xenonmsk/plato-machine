"""Benchmark controls independent of measured CPU performance."""

import json
import unittest
from copy import deepcopy
from fractions import Fraction as Q

from run import CASES, HERE, check_sources, schedule, seed

# isort: split
from report import inspect, pair
from solve import ARCHIVE


class Comparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((HERE / "results.json").read_bytes())["samples"]
        cls.src = {
            c[:2]: (c, r) for c, r in zip(CASES, json.loads(ARCHIVE.read_bytes()), strict=True)
        }

    def test_schedule(self):
        check_sources()
        self.assertEqual([(tuple(t["inputs"]), t["arm"]) for t in self.data], list(schedule()))
        for t in self.data:
            self.assertEqual(seed(t["inputs"], t["arm"]), Q(t["seed"]))

    def test_local_proof(self):
        for i in (0, 2, 4):
            a, b = self.data[i : i + 2]
            pair(a["result"], b["result"])
            self.assertEqual(a["result"]["inner_masses"], b["result"]["inner_masses"])

    def test_method_swap(self):
        t = deepcopy(self.data[0])
        t["arm"] = "theory"
        with self.assertRaises(ValueError):
            inspect(self.src, t)

    def test_shortcut(self):
        t = deepcopy(self.data[0])
        t["calls"]["point"] = 1
        with self.assertRaises(ValueError):
            inspect(self.src, t)

    def test_missing_trial(self):
        t = deepcopy(self.data[0])
        t["changes"] = t["changes"][:-1]
        with self.assertRaises(ValueError):
            inspect(self.src, t)

    def test_total(self):
        t = deepcopy(self.data[0])
        t["total"]["cpu_us"] += 1
        with self.assertRaises(ValueError):
            inspect(self.src, t)

    def test_failed_root_identity(self):
        a, b = self.data[:2]
        t = deepcopy(b["result"])
        t["mass"][0] = "0"
        with self.assertRaises(ValueError):
            pair(a["result"], t)


if __name__ == "__main__":
    unittest.main()
