"""Exercise the catalogue checker, including common publication errors."""

import gzip
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from contextlib import contextmanager
from pathlib import Path

from verification import catalogue


class CatalogueTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.data = Path(tmp.name) / "data"
        shutil.copytree(catalogue.DATA, cls.data)
        cls.packet = cls.data / "solutions" / "9_5_1.json.gz"

    @contextmanager
    def edit(self, file):
        original = file.read_bytes()
        obj = catalogue.load(file)
        try:
            yield obj
            contents = json.dumps(obj).encode()
            file.write_bytes(gzip.compress(contents) if file.suffix == ".gz" else contents)
            catalogue.check_catalogue(self.data)
        finally:
            file.write_bytes(original)

    def test_catalogue(self):
        periods, shapes = catalogue.check_catalogue(self.data)
        self.assertGreater(periods, 14 * catalogue.H)
        self.assertGreater(shapes * 10000, catalogue.H)

    def test_changed_rounding(self):
        with (
            self.assertRaisesRegex(ValueError, "rounding"),
            self.edit(self.data / "intervals.json") as d,
        ):
            d["orbits"][0]["phases"][0]["x"]["significant_digits"] += 1

    def test_changed_period_interval(self):
        with (
            self.assertRaisesRegex(ValueError, "T_star bounds"),
            self.edit(self.data / "intervals.json") as d,
        ):
            period = d["orbits"][0]["phases"][1]["T_star"]
            period["lo_num"] = str(int(period["lo_num"]) + 1)

    def test_changed_side_interval(self):
        with (
            self.assertRaisesRegex(ValueError, "bounds"),
            self.edit(self.data / "intervals.json") as d,
        ):
            phase = d["orbits"][0]["phases"][0]
            lo = phase["sides_num"][0][0]
            phase["sides_num"][0][0] = str(int(lo) - 100)

    def test_duplicate_phase(self):
        with (
            self.assertRaisesRegex(ValueError, "phase order"),
            self.edit(self.data / "intervals.json") as d,
        ):
            d["orbits"][0]["phases"][1]["phase"] = "0"

    def test_posterior(self):
        with self.assertRaisesRegex(ValueError, "posterior"), self.edit(self.packet) as d:
            d["levels"][-1]["error"] = "1"

    def test_adjusted_duration(self):
        with self.assertRaisesRegex(ValueError, "T_free bounds"), self.edit(self.packet) as d:
            # Stay well inside the preceding box but change the final period interval.
            d["levels"][-1]["adjusted"][0][4] += 10**30

    def test_wrong_energy(self):
        with self.assertRaisesRegex(ValueError, "energy"), self.edit(self.packet) as d:
            d["base"]["E"] = -d["base"]["E"]

    def test_lost_node(self):
        with self.assertRaisesRegex(ValueError, "number of nodes"), self.edit(self.packet) as d:
            d["first_evaluation"].pop()

    def test_changed_velocity(self):
        with self.assertRaisesRegex(ValueError, "digest"), self.edit(self.packet) as d:
            d["levels"][-1]["adjusted"][0][2] += 1

    def test_swapped_csv_rows(self):
        path = self.data / "starts.csv"
        rows = path.read_bytes().splitlines(keepends=True)
        path.write_bytes(b"".join([rows[0], rows[2], rows[1], *rows[3:]]))
        try:
            with self.assertRaisesRegex(ValueError, "starts.csv"):
                catalogue.check_catalogue(self.data)
        finally:
            path.write_bytes(b"".join(rows))

    def test_missing_solution_with_optimization(self):
        packet = self.packet.read_bytes()
        self.packet.unlink()
        try:
            result = subprocess.run(
                [sys.executable, "-BO", catalogue.__file__, "--data", str(self.data)],
                capture_output=True,
                text=True,
                cwd=self.data,
            )
            self.assertEqual(result.returncode, 1)
            self.assertIn(self.packet.name, result.stderr)
            self.assertNotIn("Traceback", result.stderr)
        finally:
            self.packet.write_bytes(packet)

    def test_closed_intervals_sharing_an_endpoint(self):
        self.assertEqual(catalogue.gap((1, 2), (2, 3)), 0)


if __name__ == "__main__":
    unittest.main()
