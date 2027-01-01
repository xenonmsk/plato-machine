"""Check batch accounting, resume integrity and compatibility with export."""

import json
import subprocess
import sys
import tempfile
import unittest
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "verification"


class BatchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with patch.object(sys, "path", [str(TOOLS), *sys.path]):
            cls.batch = import_module("batch")

    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.work = Path(temporary.name)
        self.source = self.work / "input.jsonl"
        self.output = self.work / "proofs"
        self.args = SimpleNamespace(
            source=self.source,
            output=self.output,
            start=1,
            limit=1,
            method="direct",
            workers=1,
            resume=False,
        )

    def test_invalid_lines_and_changed_input(self):
        self.source.write_bytes(b'skip\n{}\n\n{"m":2,"m":3}\n{"x":NaN}\n')
        self.args.start = 2
        self.args.limit = 4
        with patch.object(self.batch.certify, "certify") as check:
            status = self.batch.run(self.args)
            check.assert_not_called()
        self.assertEqual(status["invalid"], 4)
        self.assertTrue(status["exhausted"])
        self.assertTrue((self.output / "rows/00000005.json").exists())
        self.args.resume = True
        self.assertEqual(self.batch.run(self.args), status)
        self.source.write_bytes(self.source.read_bytes() + b" ")
        with self.assertRaisesRegex(ValueError, "Source"):
            self.batch.run(self.args)

    def test_checkpoint_and_pin_integrity(self):
        self.source.write_bytes(b"{}\n{ }\n")
        self.batch.run(self.args)
        with self.assertRaises(FileExistsError):
            self.batch.run(self.args)
        self.args.resume = True
        self.args.limit = 2
        with patch.object(self.batch, "_software", return_value={}):
            with self.assertRaisesRegex(ValueError, "software"):
                self.batch.run(self.args)
        checkpoint = self.output / "rows/00000001.json"
        row = json.loads(checkpoint.read_bytes())
        row["payload"]["result"]["status"] = "included"
        checkpoint.write_bytes(self.batch.encode(row) + b"\n")
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            self.batch.run(self.args)
        self.assertFalse((self.output / "rows/00000002.json").exists())

    def test_center_capacity_can_retry_with_wider_arithmetic(self):
        raw = (ROOT / "examples/validation/pair.jsonl").read_bytes().splitlines()[0]
        with patch.object(
            self.batch.certify,
            "certify",
            side_effect=[
                ValueError("Numerical flight 0 failed: capacity"),
                {"method": "extended"},
            ],
        ) as run:
            result = self.batch._compute(
                raw, self.batch.digest(raw), False, ["direct", "extended"], 1
            )
        self.assertEqual(result["status"], "included")
        self.assertEqual(run.call_args.args[2], "extended")

    def test_retry_policy_and_duplicate_source(self):
        raw = (ROOT / "examples/validation/pair.jsonl").read_bytes().splitlines()[0]
        key = self.batch.digest(raw)
        methods = ["direct", "extended"]
        with patch.object(
            self.batch.certify,
            "certify",
            side_effect=[
                ValueError("Strict inclusion failed"),
                ValueError("Segment enclosure failed"),
                ValueError("Syzygy word mismatch"),
            ],
        ) as check:
            result = self.batch._compute(raw, key, False, methods, 1)
            self.assertEqual(result["status"], "inconclusive")
            self.assertEqual([r["method"] for r in result["failures"]], methods)
            self.batch._compute(raw, key, False, methods, 1)
            self.assertEqual(check.call_count, 3)
            # A duplicate beyond --limit makes export ambiguous even for the first row.
            self.source.write_bytes(raw + b"\n " + raw + b"\n")
            self.assertEqual(self.batch.run(self.args)["invalid"], 1)
            self.assertEqual(check.call_count, 3)

    @unittest.skipUnless(
        all(
            (TOOLS / "build" / name).is_file()
            for name in ("polish", "interval128", "interval192")
        ),
        "Build interval kernels",
    )
    def test_direct_resume_export_and_tampering(self):
        from trisolaris import prepare_candidate

        candidate = prepare_candidate(
            dict(x=0.0026853656879186095, y=0.4205139234134632, T=1.7803915330283837)
        )
        line = b"  " + json.dumps(candidate).encode() + b" \r\n"
        self.source.write_bytes(line + b'{"arcs":[]}\n')
        command = [
            sys.executable,
            TOOLS / "batch.py",
            self.source,
            "-o",
            self.output,
            "--method",
            "direct",
        ]
        first = subprocess.run([*command, "--limit", "1"], text=True, capture_output=True)
        self.assertEqual(first.returncode, 0, first.stderr)
        self.assertEqual(json.loads(first.stdout)["included"], 1)
        path = self.output / "00000001.cert.json"
        stamp = path.stat().st_mtime_ns
        self.assertEqual(
            json.loads(path.read_bytes())["input_sha256"], self.batch.digest(line.strip())
        )
        resume = [*command, "--limit", "2", "--resume"]
        second = subprocess.run(resume, text=True, capture_output=True)
        self.assertEqual(second.returncode, 1, second.stderr)
        status = json.loads(second.stdout)
        self.assertEqual(
            (status["included"], status["invalid"], status["processed"]), (1, 1, 2)
        )
        self.assertEqual(path.stat().st_mtime_ns, stamp)
        export = subprocess.run(
            [sys.executable, TOOLS / "export.py", self.source, path, "-o", self.work / "table"],
            text=True,
            capture_output=True,
        )
        self.assertEqual(export.returncode, 0, export.stderr)
        path.write_bytes(b"{}")
        changed = subprocess.run(resume, text=True, capture_output=True)
        self.assertEqual(changed.returncode, 2)
        self.assertIn("Changed certificate", changed.stderr)
        self.assertEqual(path.read_bytes(), b"{}")


if __name__ == "__main__":
    unittest.main()
