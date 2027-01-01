"""Regression checks for close approaches, including normalized decimal output."""

import json
import subprocess
import sys
import tempfile
import unittest
from decimal import Decimal as D
from decimal import localcontext
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

from trisolaris import verify_orbit

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples" / "encounters"


class EncounterTests(unittest.TestCase):
    def test_rotated_joint_and_wrong_velocity(self):
        with patch.object(sys, "path", [str(ROOT / "verification"), *sys.path]):
            replay = import_module("cartesian_replay")
        scale = replay.S
        # Two nodes in frames differing by 90 degrees. Only kinematic
        # assembly is tested here, without asserting a physical orbit.
        q = list(map(D, [-1, 0, 1, 0, 0, 0]))
        rotated = list(map(D, [0, -1, 0, 1, 0, 0]))
        brake = q + [D(0)] * 6
        far = rotated + [D(0)] * 6
        disk = [[-scale, 0, 0], [scale, 0, 0], [0, 0, 0]]
        w = dict(
            centre=dict(E=-scale, X=[[0, 0, 0, 0, scale, scale]] * 2),
            bounds=dict(labelled_brakes=[disk, disk]),
        )
        a = q + list(map(D, [0, 1, 0, 1, 0, -2]))
        b = rotated + list(map(D, [1, 0, 1, 0, -2, 0]))
        with localcontext() as ctx:
            ctx.prec = 90
            self.assertEqual(max(replay.residuals([brake, a, b, far], w).values()), 0)
        b[6] += 1
        self.assertEqual(replay.residuals([brake, a, b, far], w)["joint_velocity"], 1)

    def test_wide_to_common_grid(self):
        with patch.object(sys, "path", [str(ROOT / "verification"), *sys.path]):
            shooting = import_module("shooting")
        step = 1 << 32
        for sign in (-1, 1):
            for offset in (0, 1, step - 1):
                for rad in (0, 1, step - 1, step + 1):
                    x = sign * (7 * step + offset)
                    row = [10, 3 * step + 1] + [x, rad] * 18
                    out = shooting._coarsen(row)
                    self.assertEqual(out[:2], [10, 3])
                    mid, r = out[2:4]
                    self.assertLessEqual((mid - r) * step, x - rad)
                    self.assertGreaterEqual((mid + r) * step, x + rad)
        deep = shooting._coarsen([3, 1 << 88] + [-1, (1 << 88) + 1] * 18, 88)
        self.assertEqual(deep[:4], [3, 1, -1, 2])
        with self.assertRaises(ValueError):
            shooting._coarsen([1, step] + [1, -1] * 18)

    def test_close_pass_reintegration(self):
        row = json.loads((EXAMPLES / "candidates.jsonl").read_text().splitlines()[0])
        report = verify_orbit(row)
        self.assertTrue(report["passed"], report)
        self.assertLess(report["edge_error"], 1e-9)
        self.assertLess(report["edge_velocity_error"], 1e-9)
        self.assertLess(report["energy_error"], 1e-8)
        self.assertLess(report["sampled_clearance"], 0.0002)
        self.assertEqual(len(report["syzygy"]), 238)

    def test_narrow_witness(self):
        data = ROOT / "examples" / "narrow"
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "result"
            result = subprocess.run(
                [
                    sys.executable,
                    ROOT / "verification" / "export.py",
                    data / "candidate.jsonl",
                    data / "local.cert.json",
                    "-o",
                    out,
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(json.loads(result.stdout)["starts"], 2)
            self.assertEqual(
                (out / "starts.csv").read_text(), (data / "starts.csv").read_text()
            )
            witness = json.loads((data / "local.cert.json").read_bytes())
            self.assertEqual(witness["method"], "narrow")
            self.assertEqual(witness["box_radius"], (1 << 197) // 10**34)
            self.assertLess(witness["posterior_radius"] * 10**37, 1 << 197)

    def test_archived_coordinates(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "result"
            result = subprocess.run(
                [
                    sys.executable,
                    ROOT / "verification" / "export.py",
                    EXAMPLES / "candidates.jsonl",
                    EXAMPLES / "grid.cert.json",
                    EXAMPLES / "s60.cert.json",
                    "-o",
                    out,
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            summary = json.loads(result.stdout)
            self.assertEqual(summary["mode"], "assuming_stored_enclosures")
            self.assertEqual(summary["distinct_pairs"], 1)
            self.assertEqual(summary["starts"], 4)
            self.assertEqual(
                (out / "starts.csv").read_text(), (EXAMPLES / "starts.csv").read_text()
            )
