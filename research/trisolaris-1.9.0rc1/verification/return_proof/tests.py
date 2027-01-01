"""Receipt controls. The optional native mode recomputes the parent."""

import copy
import json
import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

from match import compare
from proof import canonical, fingerprint, inspect, mass, prove, settings, split

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "arb_mass/examples/inputs/S2.json"
NATIVE = "--native" in sys.argv
if NATIVE:
    sys.argv.remove("--native")
RECEIPT = None
if "--receipt" in sys.argv:
    pos = sys.argv.index("--receipt")
    RECEIPT = Path(sys.argv.pop(pos + 1))
    sys.argv.pop(pos)


class Tests(unittest.TestCase):
    def test_profiles(self):
        for radius, steps, bits in ((10, 0, 0), (80, True, 0), (80, 1, 0.0), (90, 2, 320)):
            with self.assertRaises(ValueError):
                settings("deep", radius, steps, bits)
        self.assertEqual(settings("deep", 155, 0, 310)[-1], 310)

    def test_framing(self):
        p, e, a = split("steps 3\nevent_header\napproach_header\nsuccess\n")
        self.assertEqual(p, "steps 3\nsuccess\n")
        self.assertEqual((e, a), ("event_header\n", "approach_header\n"))
        for bad in (
            "event_only\n",
            "steps 3\napproach_log\nevent_header\nsuccess\n",
            "steps 3\nevent_header\ninvalid\nsuccess\n",
        ):
            with self.assertRaises(ValueError):
                split(bad)

    def test_input(self):
        for s in ('{"x":0,"x":1}', '{"G":0}'):
            with self.assertRaises(ValueError):
                mass.inputs(json.loads(s, object_pairs_hook=mass.unique))

    @unittest.skipUnless(NATIVE or RECEIPT, "requires --native or --receipt")
    def test_parent(self):
        r = (
            prove(PARENT)
            if NATIVE
            else json.loads(RECEIPT.read_bytes(), object_pairs_hook=mass.unique)
        )
        self.assertEqual(r, inspect(PARENT, r))
        self.assertTrue(r["least_labelled_period"])
        self.assertEqual(r["event_log"].count("event_area "), 17)
        exact = json.loads((HERE.parent / "normal_form/roots/S2.json").read_bytes())
        self.assertEqual(exact["input_sha256"], r["input_sha256"])
        for field in ("x", "y", "half"):
            a, b = map(Q, r["arithmetic"]["root_box"][field])
            u, v = map(Q, exact["arithmetic"]["root_box"][field])
            self.assertTrue(a < u <= v < b)
        wrong = copy.deepcopy(r)
        wrong["arithmetic"]["T_star"] = ["1", "1"]
        self.assertRaises(ValueError, inspect, PARENT, wrong)
        for field in ("input_sha256", "event_log", "approach_log", "record_sha256"):
            wrong = copy.deepcopy(r)
            wrong[field] = wrong[field][3:]
            with self.assertRaises(ValueError):
                inspect(PARENT, wrong)
        for field, event in (
            ("event_log", "event_area "),
            ("approach_log", "approach_block "),
            ("approach_log", "approach_node "),
        ):
            wrong = copy.deepcopy(r)
            lines = wrong[field].splitlines(keepends=True)
            lines.remove(next(t for t in lines if t.startswith(event)))
            wrong[field] = "".join(lines)
            del wrong["record_sha256"]
            wrong["record_sha256"] = fingerprint(canonical(wrong))
            self.assertRaises(ValueError, inspect, PARENT, wrong)

    def test_nesting(self):
        def example(lo, h):
            return dict(
                input_sha256="same",
                record_sha256="example",
                arithmetic=dict(
                    mass_box=[[1, 1]] * 3,
                    T_star=[1, 2],
                    posterior_radius="1/100",
                    root_box=dict.fromkeys(("x", "y", "half"), [lo, h]),
                ),
            )

        a = example(0, 1)
        b = example("1/3", "2/3")
        self.assertTrue(compare(a, b)["same_local_root"])
        with self.assertRaises(ValueError):
            compare(a, example(3, 5))


if __name__ == "__main__":
    unittest.main()
