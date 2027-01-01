"""Offline recovery, physics, relabelling and deliberate failures."""

import json
import subprocess
import sys
import tempfile
import unittest
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path

from catalogue import HERE, I, catalogue, invariants, pinned, sha
from cli import encode, verify
from clocks import compare, csv_text, periods
from search import cube_root, parse, search


class TestInverse(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = catalogue()
        cls.lookup = {r.name: r for r in cls.rows}

    def run_query(self, cmd):
        return search(self.rows, parse(cmd.split())[0])

    def test_inventory(self):
        r = self.run_query("")
        self.assertEqual(
            r["summary"],
            dict(considered=99, matched=99, unresolved=0, excluded=0, status="matched"),
        )
        self.assertEqual(len(self.lookup), 99)
        self.assertEqual(self.run_query("--J zero")["summary"]["matched"], 25)
        self.assertEqual(self.run_query("--winding 0 0 0")["summary"]["matched"], 15)
        self.assertEqual(
            self.run_query("--order any --direction either")["summary"]["matched"], 99
        )

    def test_exact_mass_inside_nonpoint_box_is_unresolved(self):
        row = self.lookup["cancel-48-m1"]
        value = row.masses[2].lo
        report = self.run_query(f"--id {row.name} --masses 1 1 {value}")
        self.assertEqual(report["summary"]["status"], "unresolved")
        self.assertEqual(
            report["unresolved"][0]["possibilities"][0]["unknown"], ["mass_3:boundary"]
        )
        report = self.run_query("--id cancel-48-m1 --masses 1 1 0.14:0.15 --J zero")
        self.assertEqual(len(report["matches"]), 1)

    def test_equal_mass_zero_momentum_not_in_sample(self):
        report = self.run_query("--masses 1 1 1 --J zero --order any --direction either")
        self.assertEqual(report["summary"]["status"], "excluded_in_catalogue")
        for row in report["excluded"]:
            self.assertEqual(len(row["rejected"]), 12)
            self.assertTrue(all(t["failed"] for t in row["rejected"]))

    def test_unassessed_is_distinct_from_disproved(self):
        report = self.run_query("--stability spatial-elliptic")
        self.assertEqual(
            (report["summary"]["matched"], report["summary"]["unresolved"]), (38, 61)
        )
        r = self.run_query("--family s2 --stability planar-elliptic")
        self.assertEqual([o["id"] for o in r["matches"]], ["s2-parent", "s2-q8"])
        self.assertEqual(
            self.run_query("--family s2 --thickness 0 0.1")["summary"]["status"], "unresolved"
        )
        self.assertEqual(
            self.run_query("--family s2 --period 0 5 --thickness 0 0.1")["summary"]["status"],
            "excluded_in_catalogue",
        )
        self.assertEqual(
            self.run_query("--family equal --normal-frequency 0 0.5")["summary"]["matched"], 38
        )

    def test_energy_similarity(self):
        ref = self.lookup["equal-16-p1"]
        row = self.run_query("--id equal-16-p1 --energy -4")["matches"][0]
        self.assertEqual(row["period"], (ref.period / 8).endpoints())
        self.assertEqual(row["momentum"], (ref.momentum / 2).endpoints())
        self.assertEqual(row["positions"][2][0], (ref.q[2][0] / 4).endpoints())
        self.assertEqual(row["velocities"][0][1], (ref.v[0][1] * 2).endpoints())
        self.assertEqual(row["thickness"], ref.thickness.endpoints())

    def test_fit_physical_invariants(self):
        for filters in (
            "--fit-period 3/2",
            "--fit-momentum 2 --direction either",
            "--energy=-1/3",
        ):
            answer = self.run_query(filters)
            self.assertEqual(len(answer["matches"]), 74 if "momentum" in filters else 99)
            for x in answer["matches"]:
                q, v = (
                    tuple(tuple(I(*t) for t in vec) for vec in x[k])
                    for k in ("positions", "velocities")
                )
                masses = tuple(I(*t) for t in x["masses"])
                e, j = invariants(masses, q, v)
                self.assertTrue(e.overlaps(I(*x["energy"])))
                self.assertTrue(j.overlaps(I(*x["momentum"])))
                if "fit-period" in filters:
                    self.assertEqual(x["period"], ["3/2", "3/2"])
                if "fit-momentum" in filters:
                    self.assertEqual(x["momentum"], ["2", "2"])
                old = self.lookup[x["id"]]
                scale = I(*x["scale"])
                self.assertTrue((old.period * scale * scale * scale).overlaps(I(*x["period"])))
                self.assertTrue(
                    (old.momentum * x["time_direction"] * scale).overlaps(I(*x["momentum"]))
                )

    def test_fit_with_bounds(self):
        r = self.run_query("--family cancel --fit-period 100 --energy-window=-2:-0.5 --J zero")
        self.assertEqual(
            [x["id"] for x in r["matches"]], ["cancel-48-m1", "cancel-64-m1", "cancel-100-m1"]
        )
        self.assertEqual(
            self.run_query("--family cancel --fit-momentum 1")["summary"]["status"],
            "excluded_in_catalogue",
        )
        r = self.run_query("--family equal --fit-period 100 --period 100 100")
        self.assertEqual(len(r["matches"]), 38)

    def test_body_permutation_and_time_reversal(self):
        cmd = "--id asym-3-2-1-2717-m1 --masses 1 3 2 --winding 1 1 -2717 --momentum positive"
        self.assertEqual(
            self.run_query(cmd + " --order any")["summary"]["status"], "excluded_in_catalogue"
        )
        r = self.run_query(cmd + " --order any --direction either")
        self.assertEqual(len(r["matches"]), 1)
        row = r["matches"][0]
        self.assertEqual(row["labels"], [3, 1, 2])
        self.assertEqual(row["time_direction"], -1)
        self.assertEqual(row["syzygy"], dict(block="32", copies=2718, count=5436))
        ref = self.lookup[row["id"]]
        self.assertEqual(row["velocities"][0][1], (-ref.v[2][1]).endpoints())
        self.assertEqual(row["positions"][0][0], ref.q[2][0].endpoints())

    def test_words(self):
        self.assertEqual(self.run_query("--word 21*15")["matches"][0]["id"], "equal-16-p1")
        self.assertEqual(
            self.run_query("--word 12*15")["summary"]["status"], "excluded_in_catalogue"
        )
        self.assertEqual(
            self.run_query("--word 12*15 --cyclic")["matches"][0]["id"], "equal-16-p1"
        )
        r = self.run_query("--family s2 --word 32121212121212123*14")
        self.assertEqual(len(r["matches"]), 3)
        self.assertTrue(all(row["syzygy"]["count"] == 238 for row in r["matches"]))
        self.assertEqual(
            self.run_query("--syzygies 136 --family s2")["matches"][0]["id"], "s2-q8"
        )

    def test_period_orientation_pairs(self):
        for triple, p in (("3-1-2", 217), ("3-2-1", 2717), ("2-1-3", 978)):
            for count, sign in ((p, 1), (p + 1, -1)):
                times = []
                for sense in ("m", "p"):
                    row = self.run_query(f"--id asym-{triple}-{count}-{sense}1 --energy -3")[
                        "matches"
                    ][0]
                    times.append(I(*row["period"]))
                self.assertGreater(((times[0] - times[1]) * sign).lo, 0)

    def test_energy_and_momentum_clocks(self):
        rows = compare(self.rows)
        self.assertEqual(csv_text(rows), (HERE / "clocks.csv").read_text())
        self.assertEqual(sum(Q(r["gap_energy_hi"]) < 0 for r in rows), 10)
        self.assertEqual(sum(Q(r["gap_momentum_lo"]) > 0 for r in rows), 37)
        self.assertEqual(sum(bool(r["lambda_lo"]) for r in rows), 10)
        with self.assertRaises(ValueError):
            compare(self.rows[1:])
        with self.assertRaises(ValueError):
            periods(self.rows[0], self.rows[0])
        # The two classes at this winding have a tiny gap at fixed energy.
        # An energy mismatch of only 2e-22 is sufficient to reverse it.
        plus = self.lookup["asym-3-2-1-2718-p1"]
        minus = self.lookup["asym-3-2-1-2718-m1"]
        self.assertLess(minus.period.hi, plus.period.lo)
        shifted = self.run_query("--id asym-3-2-1-2718-m1 --energy=-0.9999999999999999999998")
        self.assertGreater(I(*shifted["matches"][0]["period"]).lo, plus.period.hi)

    def test_cube_root(self):
        for z in (Q(1, 8), Q(1, 10**350), Q(10**316), Q(7, 9)):
            b = cube_root(I(z))
            self.assertLessEqual(b.lo**3, z)
            self.assertGreaterEqual(b.hi**3, z)
        self.assertEqual(cube_root(I(8)).endpoints(), ["2", "2"])

    def test_bad_inputs(self):
        for cmd in (
            "--id typo",
            "--family asym --id s2-parent",
            "--energy 0",
            "--energy 1",
            "--energy nan",
            "--energy=-1e99999999",
            "--momentum 2:1",
            "--period 4 3",
            "--masses 1 -1 1",
            "--masses 1 1 1:2:3",
            "--word 104",
            "--word 21*300000",
            "--cyclic",
            "--fit-period 0",
            "--fit-momentum 0",
            "--energy-window=-2:1",
        ):
            with self.subTest(cmd=cmd), self.assertRaises(ValueError):
                self.run_query(cmd)

    def test_tampering(self):
        report = self.run_query("--id s2-q8")
        self.assertEqual(verify(self.rows, encode(report)), report)
        for key, val in (
            ("energy", ["-2", "-2"]),
            ("time_direction", True),
            ("period", ["0", "0"]),
            ("replay", ["invalid"]),
            ("sources", []),
        ):
            fake = deepcopy(report)
            fake["matches"][0][key] = val
            with self.subTest(field=key), self.assertRaises(ValueError):
                verify(self.rows, encode(fake))
        with self.assertRaises(ValueError):
            verify(self.rows, '{"query":1,"query":2}')
        with self.assertRaises(ValueError):
            verify(self.rows, encode(report), parse([])[0])
        with self.assertRaises(ValueError):
            pinned(HERE / "sources.json", sha(b""))

    def test_cli_export(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "answer.json"
            args = ["--family", "s2", "--syzygies", "136"]

            def call(*tokens):
                return subprocess.run(
                    [sys.executable, str(HERE), *tokens],
                    cwd=tmp,
                    capture_output=True,
                    text=True,
                )

            r = call("search", *args, "--save", path)
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(json.loads(path.read_bytes())["matches"][0]["id"], "s2-q8")
            self.assertNotEqual(call("search", "--save", path).returncode, 0)
            self.assertEqual(call("verify", path, *args).returncode, 0)
            self.assertNotEqual(call("verify", path, "--family", "asym").returncode, 0)


if __name__ == "__main__":
    unittest.main()
