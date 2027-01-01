"""Checks on exported integer bounds, independent of the native replay build."""

import copy
import csv
import hashlib
import io
import json
import subprocess
import sys
import tempfile
import unittest
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from verification import catalogue

ROOT = Path(__file__).resolve().parents[1]
PROOFS = ROOT / "verification"
EXAMPLES = ROOT / "examples" / "validation"
PAIR = EXAMPLES / "pair.jsonl"
FIRST, SECOND = [EXAMPLES / f"row-{j}.json" for j in (1, 2)]


class ExportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # The verifier also runs directly, without a package installation.
        with patch.object(sys, "path", [str(PROOFS), *sys.path]):
            cls.export = import_module("export")
            cls.geometry = import_module("freefall")
        cls.proof, cls.digest = cls.export._read_witness(FIRST)
        key = cls.proof["input_sha256"]
        cls.record = cls.export._inputs(PAIR, {key})[1][key][1]

    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.folder = Path(directory.name) / "tables"

    def test_pair_rounding_and_catalogue(self):
        # Select in reverse order. Neither candidate IDs nor file names select rows.
        cmd = [
            sys.executable,
            PROOFS / "export.py",
            PAIR,
            SECOND,
            FIRST,
            "--compare",
            "--against",
            ROOT / "data/starts.csv",
            "-o",
            self.folder,
        ]
        run = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(run.returncode, 0, run.stderr)
        summary = json.loads(run.stdout)
        self.assertEqual(summary["mode"], "assuming_stored_enclosures")
        self.assertEqual(summary["distinct_pairs"], 1)
        self.assertEqual(summary["catalogue_pairs"], 200)
        self.assertEqual(summary["catalogue_unresolved"], 0)
        self.assertEqual(summary["starts"], 2)
        self.assertEqual(summary["phases"], 4)

        manifest = catalogue.load(self.folder / "manifest.json")
        self.assertEqual(manifest["summary"], summary)
        for name, checksum in manifest["sha256"].items():
            self.assertEqual(
                hashlib.sha256((self.folder / name).read_bytes()).hexdigest(), checksum
            )

        table = catalogue.load(self.folder / "intervals.json")
        self.assertEqual(table["denominator"], str(catalogue.H))
        orbits = table["orbits"]
        self.assertEqual([o["input_row"] for o in orbits], [2, 1])
        rows = []
        for orbit in orbits:
            self.assertEqual(orbit["symmetry"], "equal_by_reversal")
            original = catalogue.load((FIRST, SECOND)[orbit["input_row"] - 1])
            ts = tuple(x << 195 for x in original["bounds"]["T_star"])
            for label, phase in zip(("0", "1/2"), orbit["phases"], strict=True):
                # Rebuild with the independent checker for the fixed catalogue.
                _, row = catalogue.phase_record(orbit, phase, label, ts)
                rows.append(row)
        catalogue.check_csv(self.folder / "phases.csv", rows)
        for filename in ("starts.csv", "orbits.csv"):
            catalogue.check_csv(self.folder / filename, rows[::2])
        comparisons = catalogue.load(self.folder / "comparisons.json")
        pair = comparisons["pairs"][0]
        self.assertGreater(int(pair["T_star_gap_lower_num"]) * 10**10, 341 * catalogue.H)
        self.assertGreater(int(pair["shape_gap_lower_num"]) * 100000, 365 * catalogue.H)
        self.assertEqual(comparisons["printed"][0]["rows"], 165)
        self.assertEqual(comparisons["printed"][0]["mode"], "printed_coordinates_only")

    def test_corruption(self):
        for path in (
            ("posterior_radius",),
            ("contraction", "denominator"),
            ("bounds", "T", 1),
            ("bounds", "T_star", 0),
            ("bounds", "normalized_sides", 0, 0, 0),
            ("bounds", "brake_distance_upper", 1),
            ("bounds", "node_distance_upper"),
            ("centre", "E"),
        ):
            with self.subTest(path=path):
                changed = copy.deepcopy(self.proof)
                cell = changed
                for k in path[:-1]:
                    cell = cell[k]
                cell[path[-1]] += 1
                with self.assertRaises(ValueError):
                    self.export._check_arithmetic(self.record, changed)
        bad = copy.deepcopy(self.proof)
        bad["bounds"]["labelled_brakes"][1][1][2] = -1
        with self.assertRaisesRegex(ValueError, "disks"):
            self.export._check_arithmetic(self.record, bad)

    def test_extended_requires_its_own_box(self):
        witness = dict(self.proof, method="extended")
        with self.assertRaisesRegex(ValueError, "posterior radius"):
            self.export._check_arithmetic(self.record, witness)

    def test_input_matching_and_replay_failure(self):
        tmp = self.folder.parent / "candidate.jsonl"
        key = self.proof["input_sha256"]
        line = PAIR.read_bytes().splitlines()[0]
        tmp.write_bytes(line + b"\n" + line)
        with self.assertRaisesRegex(ValueError, "multiple rows"):
            self.export._inputs(tmp, {key})
        tmp.write_bytes(line.replace(b"S68", b"XYZ"))
        with self.assertRaisesRegex(ValueError, "No exact input match"):
            self.export._inputs(tmp, {key})
        args = SimpleNamespace(candidates=PAIR, certificates=[FIRST], workers=1, integrate=True)
        with patch.object(
            self.export, "certify", side_effect=ValueError("Replay discrepancy")
        ) as replay:
            with self.assertRaisesRegex(ValueError, "Replay discrepancy"):
                self.export._table(args)
            replay.assert_called_once_with(self.record, key, "segments", 1, self.proof)

    def test_reject_two_methods_for_one_candidate(self):
        altered = dict(self.proof, method="extended")
        another = self.folder.parent / "alternate.json"
        another.write_text(json.dumps(altered))
        args = SimpleNamespace(candidates=PAIR, certificates=[FIRST, another], integrate=False)
        with self.assertRaisesRegex(ValueError, "one certificate"):
            self.export._table(args)

    def test_reversal_not_assumed(self):
        with patch.object(self.export, "reversal", side_effect=ValueError("Unresolved")):
            row = self.export._make_row(1, "one", 1, self.record, self.proof, self.digest)
        self.assertEqual(row["symmetry"], "unresolved")
        self.assertIsNone(row["distinct_starts"])
        summary = self.export._write(
            self.folder,
            dict(orbits=[row], mode="assuming_stored_enclosures"),
            dict(pairs=[], printed=[]),
        )
        self.assertEqual(summary["starts"], 2)
        with (self.folder / "starts.csv").open() as f:
            self.assertEqual(len(list(csv.DictReader(f))), 2)

    def test_shape_separation_and_exchange(self):
        args = SimpleNamespace(candidates=PAIR, certificates=[FIRST, SECOND], integrate=False)
        a, b = self.export._table(args)["orbits"]
        # Isolate the shape test by assigning the same period envelope.
        for phase in b["phases"]:
            phase["T_star"] = a["phases"][0]["T_star"]
        self.assertEqual(self.geometry.compare(a, b)["result"], "distinct")
        both = dict(id="c", phases=[a["phases"][0], b["phases"][0]])
        swapped = dict(id="d", phases=both["phases"][::-1])
        self.assertEqual(self.geometry.compare(both, swapped)["result"], "unresolved")

    def test_order_ties_and_rounding_boundaries(self):
        half = self.export.S // 2
        disk = self.export.Disk
        q = [disk(-half, 0), disk(half, 0), disk(0, half)]
        h = catalogue.H
        weak = self.geometry._cell((4 * h // 10**6, 6 * h // 10**6))
        self.assertIsNone(weak["significant_digits"])
        phase = self.geometry.normalize(q, (h, h + 1), "0")
        self.assertIsNone(phase["body_order"])
        self.assertIsNone(phase["reflect_y"])
        self.assertEqual(self.geometry.limits(phase, "x")[0], 0)
        self.assertIsNone(phase["x"]["significant_digits"])
        y = self.geometry.limits(phase, "y")
        self.assertTrue(y[0] <= h // 2 <= y[1])
        self.assertIsNone(self.geometry._cell((15 * h - 1, 15 * h + 1))["rounded"])

    def test_precision_of_printed_tables(self):
        orbit = self.export._make_row(1, "example", 1, self.record, self.proof, self.digest)
        source = io.StringIO("0.24 0.40 34.14 303.54\n")
        rows = self.geometry.printed_rows(source, False)
        coarse = self.geometry.printed_comparison(orbit, orbit["phases"][0], rows)
        self.assertGreater(int(coarse["xy_gap_lower_num"]), 0)
        self.assertEqual(coarse["xy_half_unit_overlaps"], [1])
        precise = io.StringIO("x,y\n0.2400,0.4000\n")
        rows = self.geometry.printed_rows(precise, True)
        fine = self.geometry.printed_comparison(orbit, orbit["phases"][0], rows)
        self.assertEqual(fine["xy_half_unit_overlaps"], [])
        self.assertIsNone(fine["T_star_gap_lower_num"])
        with self.assertRaises(ValueError):
            self.geometry.printed_rows(io.StringIO("0.704 0.365 127.0 60.71"), False)


if __name__ == "__main__":
    unittest.main()
