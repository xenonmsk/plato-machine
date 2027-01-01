"""Stored-input checks. The event worker is not required."""

import copy
import unittest

from events import HERE, PARENT, check, decode, read, same_parent, winding
from review import CONTROL, SOURCE, compare, solver

EXAMPLES = HERE.parents[1] / "analysis/returns/examples"
BLOCK = "32121212121212123"


class Events(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.parent = read(PARENT)
        cls.parent_log = (CONTROL / "parent-box.txt").read_text()
        cls.entries = {}
        for name in ("14-positive-0", "14-negative-6"):
            path = EXAMPLES / name
            receipt = solver.inspect(path / "launch.json", read(path / "mass.json"))
            result = check(receipt["event_log"], receipt)
            cls.entries[name] = (receipt, result)

    def test_parent(self):
        same_parent(self.parent)
        a = check(self.parent_log, self.parent, parent=True, control_bits=310)
        b = check(
            (CONTROL / "parent.txt").read_text(), self.parent, parent=True, control_bits=0
        )
        self.assertEqual((a["least_marked_period"], a["chi"]), (1, 2))
        self.assertEqual(a["half_blocks"], [BLOCK])
        self.assertEqual(len(a["dilation_zeros"]), 3)
        self.assertEqual(a["mass_bits"], 310)
        compare(a, b)
        with self.assertRaises(ValueError):
            check(self.parent_log, self.parent, parent=False, control_bits=310)

    def test_same_word(self):
        for name, (receipt, report) in self.entries.items():
            with self.subTest(name=name):
                self.assertEqual(report["least_marked_period"], 14)
                self.assertEqual(report["chi"], 1)
                self.assertEqual(report["mass_bits"], 310)
                self.assertEqual(len(report["syzygies"]), 238)
                self.assertEqual(report["half_blocks"], [BLOCK] * 7)
                self.assertEqual(report["word"], BLOCK * 14)
                self.assertEqual([m["orientation"] for m in report["marks"]], [1, -1] * 4)
                self.assertEqual(len(report["dilation_zeros"]), 27)
                self.assertTrue(all(e["velocity_floor"] > 0 for e in report["dilation_zeros"]))
                period = report["physical_period"]
                for a, b in zip(report["syzygies"], reversed(report["syzygies"]), strict=True):
                    self.assertEqual(a["middle"], b["middle"])
                    self.assertEqual(a["derivative"], [-x for x in b["derivative"][::-1]])
                    self.assertLessEqual(a["time"][0] + b["time"][0], period[1])
                    self.assertGreaterEqual(a["time"][1] + b["time"][1], period[0])
                lift = winding(report)
                target = [9, 2] if name == "14-positive-0" else [10, 2]
                self.assertEqual(lift["winding"], target)
                self.assertTrue(all(r["cut_gap_lower"] > 0 for r in lift["modes"]))
                extra = check((CONTROL / (name + ".txt")).read_text(), receipt, control_bits=0)
                compare(report, extra)

    def test_probe_and_unblinded_controls(self):
        expected = {
            "probe-223": (14, [9, 3]),
            "22-control": (22, [16, 3]),
            "22-counter": (22, [17, 3]),
            "26-negative-5": (26, [18, 4]),
            "26-positive-307": (26, [17, 2]),
        }
        for name, (q, target) in expected.items():
            path = EXAMPLES / name
            proof = solver.inspect(path / "launch.json", read(path / "proof.json"))
            result = check(proof["event_log"], proof)
            self.assertEqual(result["least_marked_period"], q)
            self.assertEqual(result["word"], BLOCK * q)
            self.assertEqual(len(result["dilation_zeros"]), 2 * q - 1)
            self.assertEqual(winding(result)["winding"], target)
            if name == "probe-223":
                other = check((CONTROL / (name + ".txt")).read_text(), proof, control_bits=0)
                compare(result, other)

    def test_omitted_event(self):
        lines = self.parent_log.splitlines(keepends=True)
        with self.assertRaises(ValueError):
            decode("".join(lines[:2] + lines[3:]))
        fields = lines[0].split()
        fields[-1] = str(int(fields[-1]) - 1)
        raw = " ".join(fields) + "\n" + "".join(lines[1:2] + lines[3:])
        with self.assertRaises(ValueError):
            check(raw, self.parent, parent=True, control_bits=310)

    def test_changed_clock(self):
        _, a = self.entries["14-positive-0"]
        for k, v in (("least_marked_period", 7), ("chi", 2), ("word", BLOCK * 13)):
            with self.assertRaises(ValueError):
                compare(a, dict(a, **{k: v}))
        b = copy.deepcopy(a)
        b["marks"][1]["orientation"] = 1
        with self.assertRaises(ValueError):
            winding(b)

    def test_mass_and_domain(self):
        receipt, _ = self.entries["14-positive-0"]
        for field in ("masses", "mass_box", "parameter"):
            b = copy.deepcopy(receipt)
            if field == "masses":
                b["release"]["masses"].reverse()
            if field == "mass_box":
                b["arithmetic"]["mass_box"].reverse()
            if field == "parameter":
                b["parameters"][6] = 309
            with self.assertRaises(ValueError):
                check(b["event_log"], b)

    def test_identity_and_source(self):
        receipt, _ = self.entries["14-negative-6"]
        with self.assertRaises(ValueError):
            solver.inspect(SOURCE, receipt)
        wrong = dict(receipt, input_sha256="0" * 64)
        with self.assertRaises(ValueError):
            solver.inspect(EXAMPLES / "14-negative-6/launch.json", wrong)
        with self.assertRaises(ValueError):
            check(receipt["event_log"], receipt, parent=True)

    def test_raw_corruption(self):
        source = self.parent_log
        with self.assertRaises(ValueError):
            decode("event_unresolved 3 sign\n")
        for kind in ("event_area", "event_dilation"):
            lines = source.splitlines()
            index = next(k for k, row in enumerate(lines) if row.startswith(kind))
            fields = lines[index].split()
            fields[6:10] = ["0"] * 4
            lines[index] = " ".join(fields)
            with self.assertRaises(ValueError):
                decode("\n".join(lines) + "\n")

    def test_odd_marked_clock(self):
        root = HERE.parents[1] / "analysis/paired/data"
        start = root / "q3-axis/launch.json"
        a = solver.inspect(start, read(root / "q3-axis/proof.json"))
        b = solver.inspect(start, read(root / "q3-envelope.json"))
        ev = check(a["event_log"], a, fold=b)
        self.assertEqual((ev["least_marked_period"], ev["chi"], ev["word"]), (3, 2, BLOCK * 6))
        self.assertEqual(winding(ev)["winding"], [2, 1])
        with self.assertRaises(ValueError):
            winding(dict(ev, chi=1))
        with self.assertRaises(ValueError):
            check(a["event_log"], a)
        with self.assertRaises(ValueError):
            check(a["event_log"], a, fold=a)
        wrong = copy.deepcopy(b)
        wrong["arithmetic"]["mass_box"][0] = ["1", "2"]
        with self.assertRaises(ValueError):
            check(a["event_log"], a, fold=wrong)
        even, _ = self.entries["14-positive-0"]
        with self.assertRaises(ValueError):
            check(even["event_log"], even, fold=b)


if __name__ == "__main__":
    unittest.main()
