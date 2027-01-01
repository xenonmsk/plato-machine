"""Control integrations must fail safely even when the period is tiny."""

import json
import subprocess
import sys
import tempfile
import unittest
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "verification" / "precision_check.py"


def run_file(path, *args):
    return subprocess.run(
        [sys.executable, str(SCRIPT), str(path), *map(str, args)],
        text=True,
        capture_output=True,
    )


class PrecisionTests(unittest.TestCase):
    def run_record(self, record):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "start.json"
            p.write_text(json.dumps(record))
            return run_file(p, "--digits", 24, "--require", 5)

    def test_reject_bad_fields(self):
        for extra in [{"masses": "111"}, {"T_free": 1}, {"z": 0}, {"G": 2}]:
            with self.subTest(extra=extra):
                result = self.run_record({"x": 0, "y": 0.4, "T": 1, **extra})
                self.assertEqual(result.returncode, 1)
                self.assertIn("Inconclusive", result.stderr)
                self.assertNotIn("build.sh", result.stderr)

    @unittest.skipUnless(
        (SCRIPT.parent / "build" / "cartesian").exists(), "Build Cartesian kernel"
    )
    def test_short_spurious_return(self):
        result = self.run_record({"vx": "1e-8", "vy": "1e-8", "T": "0.00005"})
        self.assertEqual(result.returncode, 1)
        self.assertIn("virial_error", json.loads(result.stdout)["reasons"])

    @unittest.skipUnless(
        (SCRIPT.parent / "build" / "cartesian").exists(), "Build Cartesian kernel"
    )
    def test_euler_repetition(self):
        d = json.loads((ROOT / "examples" / "seeds.jsonl").read_text().splitlines()[0])
        d["T"] = str(3 * Decimal(str(d["T"])))
        result = self.run_record(d)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("possible_repetition_3", json.loads(result.stdout)["warnings"])

    @unittest.skipUnless(
        (SCRIPT.parent / "build" / "cartesian").exists(), "Build Cartesian kernel"
    )
    def test_decimal_start(self):
        result = run_file(
            ROOT / "data" / "orbits.csv", "--row", 1, "--digits", 40, "--require", 14
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(result.stdout)
        self.assertTrue(report["passed"])
        self.assertEqual(report["status"], "numerical")
        self.assertLess(Decimal(report["mesh_disagreement"]), Decimal("1e-15"))
        self.assertLess(Decimal(report["residuals"][1]), Decimal("1e-30"))
