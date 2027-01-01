"""Reproducible seed ranking, numerical screening and recovery after interruption."""

import argparse
import itertools
import json
import math
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from unittest.mock import patch

from trisolaris import discovery
from trisolaris.cli import main

ROOT = Path(__file__).resolve().parents[1]


def _read(path):
    return list(map(json.loads, path.read_text(encoding="utf-8").splitlines()))


class DiscoveryTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.output = Path(tmp.name) / "run"
        self.seeds = ROOT / "examples/seeds.jsonl"

    def discover(self, budget, *extra):
        parser = argparse.ArgumentParser()
        discovery.add_command(parser.add_subparsers())
        args = parser.parse_args(
            [
                "discover",
                str(self.seeds),
                "--max-m",
                "9",
                "--budget",
                str(budget),
                "-o",
                str(self.output),
                *map(str, extra),
            ]
        )
        out = StringIO()
        with redirect_stdout(out):
            self.assertEqual(discovery.run(args), 0)
        return json.loads(out.getvalue())

    def test_three_shots_two_shapes_with_nearly_equal_periods(self):
        against = ("--against", ROOT / "data/starts.csv")
        summary = self.discover(0, *against)
        self.assertEqual(summary["seeds_with_plans"], 2)
        self.assertEqual(summary["total_attempts"], 0)
        prospects = _read(self.output / "prospects.jsonl")
        self.assertEqual([r["id"] for r in prospects], ["S68", "S01"])
        summary = self.discover(3, "--resume", *against)
        self.assertEqual(summary["attempts"], {"retained": 2, "near_duplicate": 1})
        first, known, second = _read(self.output / "attempts.jsonl")
        self.assertEqual(known["result"]["period_neighbors"][0]["source"], "reference-1/9_5_1")
        single = discovery._reference(ROOT / "data/orbits.csv", 1)
        orbit = discovery._orbit(known["result"]["candidate"], "known")
        [partial] = discovery._period_neighbors(orbit, single)
        self.assertEqual(partial["phases"], 1)
        self.assertTrue(partial["shape_match"])
        self.assertEqual(first["result"]["block"], second["result"]["block"])
        self.assertEqual(len(first["result"]["block"]), 42)
        near = second["result"]["period_neighbors"][0]
        self.assertLess(near["period_gap"], 1e-6)
        self.assertGreater(near["shape_gap"], 0.003)
        self.assertFalse(near["shape_match"])
        path = self.output / "candidates.jsonl"
        kept = _read(path)
        self.assertEqual([r["sign"] for r in kept], [1, -1])
        self.assertTrue(all(r["status"] == "numerical" for r in kept))
        references = list(discovery._reference(path, 1))
        hits = list(discovery._period_neighbors(references[0], references))
        self.assertEqual([r["shape_match"] for r in hits], [True, False])
        # Recreate a missing export from the journals without repeating the work.
        path.unlink()
        with (
            patch("trisolaris.seeds.analyze_seed", side_effect=AssertionError),
            patch.object(discovery, "_shoot", side_effect=AssertionError),
        ):
            self.assertEqual(summary, self.discover(3, "--resume", *against))
        self.assertEqual(_read(path), kept)

    def test_local_order_preserves_every_attempt(self):
        seed = dict(
            row=60, analysis=dict(theta=0.78546 * math.pi, beta=-13.74, max_radius=0.115)
        )
        short = list(discovery._prioritized(seed, 9, "short"))
        local = list(discovery._prioritized(seed, 9, "local"))
        self.assertEqual((short[0]["m"], short[0]["ell"]), (4, 3))
        self.assertEqual((local[0]["m"], local[0]["ell"]), (9, 7))
        self.assertCountEqual(short, local)
        self.discover(0, "--strategy", "local")
        with self.assertRaisesRegex(ValueError, "changed"):
            self.discover(0, "--resume", "--strategy", "short")

    def test_cli_all_invalid(self):
        path = self.output.parent / "empty.txt"
        path.write_text("1 2 3 4 5\n")
        out = StringIO()
        with redirect_stdout(out):
            code = main(
                ["discover", str(path), "--max-m", "9", "--budget", "0", "-o", str(self.output)]
            )
        self.assertEqual(code, 1)
        self.assertEqual(json.loads(out.getvalue())["seeds"], {"invalid": 1})

    def test_bad_rows_and_reflections(self):
        self.seeds = self.output.parent / "seeds.jsonl"
        seed = dict(vx=0.2, vy=0.3, T=10, id="a")
        records = [
            seed,
            dict(seed, vy=-0.3),
            dict(seed, T=9),
            dict(seed, T_star=0),
            dict(seed, vx=True),
            dict(seed, masses=[1, 1, 2]),
        ]
        self.seeds.write_text("\n".join(map(json.dumps, records)) + '\n{"T":1,"T":2}\n')
        stats = self.discover(5)
        self.assertEqual(stats["seeds"], {"ineligible": 1, "repeated": 1, "invalid": 5})
        self.assertTrue(stats["exhausted"])
        with self.assertRaises(FileExistsError):
            self.discover(5)
        self.seeds.write_text(json.dumps(seed))
        with self.assertRaisesRegex(ValueError, "changed"):
            self.discover(5, "--resume")

    def test_resume_partial_write_and_rejected_attempts(self):
        # Force independent failure modes without integrating additional trajectories.
        self.discover(0)
        path = self.output / "attempts.jsonl"
        path.write_bytes(b'{"incomplete"')
        with (
            patch(
                "trisolaris.seeds.generate_from_seed", side_effect=[ValueError("miss"), {}, {}]
            ),
            patch(
                "trisolaris.diagnostics.verify_orbit",
                side_effect=[
                    {"passed": False, "reasons": ["position_error"]},
                    {"passed": True, "warnings": ["possible_repetition"]},
                ],
            ),
        ):
            summary = self.discover(3, "--resume")
        self.assertEqual(
            summary["attempts"],
            {"shooting_failed": 1, "verification_failed": 1, "needs_review": 1},
        )
        self.assertEqual(_read(self.output / "candidates.jsonl"), [])
        with self.assertRaisesRegex(ValueError, "larger budget"):
            self.discover(1, "--resume")
        path.write_bytes(path.read_bytes().replace(b'"miss"', b'"edited"'))
        with self.assertRaisesRegex(ValueError, "Checkpoint mismatch"):
            self.discover(3, "--resume")
        path.write_bytes(b"")
        with self.assertRaisesRegex(ValueError, "truncated"):
            self.discover(3, "--resume")

    def test_import_with_offset(self):
        seed = _read(self.seeds)[1]
        values = f"{seed['vx']} {seed['vy']} {seed['T']} 60.7087402099844"
        path = self.output.parent / "sample.txt"
        path.write_text("# vx vy T T_star\n\nshort\n" + values + "\n")
        [(index, row, error)] = discovery._rows(path, 2, 1)
        self.assertIsNone(error)
        self.assertEqual(index, 2)
        self.assertEqual(row, dict(seed, id="2"))
        csv = path.with_suffix(".csv")
        csv.write_text("id,vx,vy,T,Ts\nS68," + values.replace(" ", ",") + "\n")
        self.assertEqual(list(discovery._rows(csv, 1, 1)), [(1, seed, None)])

    def test_scheduler_against_exhaustive_pairs(self):
        angle, radius = math.pi * 0.45, 0.6
        for beta in (1, -1):
            entry = dict(row=1, analysis=dict(theta=angle, beta=beta, max_radius=radius))
            got = [(p["m"], p["ell"], p["sign"]) for p in discovery._options(entry, 32)]
            expected = [
                (m, ell, sign)
                for m in range(3, 33)
                for ell in range(1, m)
                if math.gcd(m, ell) == 1 and 0 < (math.pi * ell / m - angle) / beta <= radius**2
                for sign in ((1, -1) if ell % 2 == 0 else (1,))
            ]
            self.assertCountEqual(got, expected)

    def test_word_and_shape_invariance(self):
        for letters in itertools.product("123", repeat=6):
            w = "".join(letters)
            self.assertEqual(discovery._least_rotation(w), min(w[i:] + w[:i] for i in range(6)))
        word = "1231221321"
        altered = (word[3:] + word[:3])[::-1].translate(str.maketrans("123", "321"))
        self.assertEqual(discovery.symbolic_block(word), discovery.symbolic_block(altered * 5))
        q, stop = [(0, 0), (2, 0), (1, 1)], [(0, 0), (1, 0), (1, 2)]

        def transform(points):
            return [(y * 3 + 1, x * 3 - 4) for x, y in points[::-1]]

        a = discovery._orbit(dict(Ts=100, q0=q, q_stop=stop, syzygy=word), "a")
        b = discovery._orbit(
            dict(Ts=100, q0=transform(stop), q_stop=transform(q), syzygy="123"), "b"
        )
        [hit] = discovery._period_neighbors(a, [b])
        self.assertTrue(hit["shape_match"])
        self.assertTrue(hit["block_conflict"])


if __name__ == "__main__":
    unittest.main()
