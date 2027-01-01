"""Command-line workflows and rejection tests for new inputs."""

import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path

from trisolaris.cli import main

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
TOOLS = ROOT / "verification"
START = '{"x":0.0026853656879186095,"y":0.4205139234134632,"T":1.7803915330283837}'


def invoke(*args):
    out, err = StringIO(), StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        code = main([str(x) for x in args])
    return code, out.getvalue(), err.getvalue()


def run_script(script, *args):
    return subprocess.run(
        [sys.executable, str(TOOLS / script), *map(str, args)],
        text=True,
        capture_output=True,
    )


class Workflows(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name)
        self.start = self.path / "start.json"
        self.start.write_text(START)

    def test_invalid_json_fails_closed(self):
        for body in ['{"x":1,"x":2}', '{"x":NaN}', '{"T":1e999}', "[]", ""]:
            self.start.write_text(body)
            with self.subTest(body=body):
                code, out, err = invoke("verify", self.start)
                self.assertEqual(code, 1)
                self.assertTrue(err)
                self.assertFalse(out)

    def test_mixed_batch(self):
        self.start.write_text("{}\n" + START + "\n")
        code, out, err = invoke("verify", self.start)
        self.assertEqual(code, 1, err)
        rows = list(map(json.loads, out.splitlines()))
        self.assertEqual(
            [(d["input_index"], d["passed"]) for d in rows], [(1, False), (2, True)]
        )
        self.assertEqual({d["status"] for d in rows}, {"numerical"})

    def test_conversion_and_analysis(self):
        self.start.write_text(json.dumps(json.loads(START), indent=2))
        dest = self.path / "euler.json"
        self.assertEqual(invoke("to-seed", self.start, "-o", dest)[0], 0)
        code, out, err = invoke("analyze", dest)
        self.assertEqual(code, 0, err)
        self.assertAlmostEqual(json.loads(out)["ratio"], 0.55983, places=5)
        self.assertEqual(invoke("to-seed", self.start, "-o", dest)[0], 1)

    def test_shooting_schema(self):
        record = json.loads(
            (EXAMPLES / "validation" / "pair.jsonl").read_text().splitlines()[0]
        )
        for patch in (
            {"G": 2},
            {"mass": [1, 1, 2]},
            {"certified": True},
            {"T": 1},
            {"masses": [1, True, 1]},
            {"m": -1},
            {"v0": [[0, 0]] * 3},
        ):
            self.start.write_text(json.dumps({**record, **patch}))
            dest = self.path / "bad.json"
            result = run_script("certify.py", self.start, "-o", dest)
            self.assertEqual(result.returncode, 1)
            self.assertIn("Inconclusive", result.stderr)
            self.assertNotIn("build.sh", result.stderr)
            self.assertFalse(dest.exists())

    def test_archived_comparison(self):
        result = run_script("pair.py")
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(result.stdout)
        self.assertEqual(report["mode"], "assuming_stored_enclosures")
        self.assertGreater(report["T_star_gap_lower_num"] * 10**9, 34 * report["denominator"])

    @unittest.skipUnless(
        (TOOLS / "build" / "polish").is_file(), "Build interval kernels for replay"
    )
    def test_replay_rejects_substitution(self):
        candidate = self.path / "candidate.json"
        dest = self.path / "certificate.json"
        self.assertEqual(invoke("prepare", self.start, "-o", candidate)[0], 0)
        result = run_script("certify.py", candidate, "-o", dest)
        self.assertEqual(result.returncode, 0, result.stderr)
        witness = json.loads(dest.read_bytes())
        independent = run_script("cartesian_replay.py", candidate, dest, "--digits", "24")
        self.assertEqual(independent.returncode, 0, independent.stderr)
        report = json.loads(independent.stdout)
        self.assertTrue(report["passed"])
        self.assertEqual(report["status"], "numerical")
        self.assertEqual(report["flights"], 2)
        job = ["certify.py", candidate, "--replay", dest]
        self.assertEqual(run_script(*job).returncode, 0)
        invalid = {**witness, "posterior_radius": 0}
        dest.write_text(json.dumps(invalid))
        self.assertIn("certificate differs", run_script(*job).stderr)
        record = json.loads(candidate.read_bytes())
        record["q_stop"][0][0] = float(record["q_stop"][0][0]) + 0.001
        candidate.write_text(json.dumps(record))
        self.assertIn("Different candidate", run_script(*job).stderr)
        # Even after recomputing the input digest, the labelled end must agree.
        witness["input_sha256"] = hashlib.sha256(candidate.read_bytes()).hexdigest()
        dest.write_text(json.dumps(witness))
        self.assertIn("Labelled brake mismatch", run_script(*job).stderr)
