"""Synthetic log tests. All physical values here are fixtures, not integrations."""

import copy
import json
import tempfile
import unittest
from decimal import Decimal
from pathlib import Path

if __package__:
    from . import analysis
else:
    import analysis

NS = analysis.NANO


def fixture():
    """Complete the first tile for each arm, with one synthetic candidate."""
    config = dict(seconds=1, rounds=1, workers=2, power="AC Power")
    slots = []
    for i, arm in enumerate(("sofia", "trisolaris", "trisolaris", "sofia")):
        slots.append(
            dict(
                slot=i,
                arm=arm,
                start=(i + 1) * NS,
                stop=(i + 2) * NS,
                elapsed_ns=NS if i < 2 else 2 * NS,
                power="AC Power",
                cpu_s=0.4 if i < 2 else 1.8,
            )
        )
    final = dict(totals=[2 * NS] * 2, target=2 * NS)
    logs = {"config.json": config, "slots.jsonl": slots, "finished.json": final}
    points, cells = next(analysis.tiles(6))
    i, j = points[0]
    x, y = i * 3 / 64, j * 3 / 64
    for arm, begin, end, cpu in (("sofia", 1, 4, 1), ("trisolaris", 2, 3, 1.5)):
        rows = [dict(kind="ready", wall_ns=100, cpu_ns=50, data=dict(method=arm, workers=2))]
        for index, p in enumerate(sorted(cells)):
            e = [[3, 0.1 if p == (i, j) else 1.0]]
            rows.append(
                dict(
                    kind="cell",
                    wall_ns=begin * NS + index + 1,
                    cpu_ns=100 + index,
                    data=dict(i=p[0], j=p[1], level=6, steps=10, events=e),
                )
            )
        prop = dict(
            i=i, j=j, x=x, y=y, level=6, peak=int(arm == "trisolaris"), time=3, speed=0.1
        )
        rows.append(
            dict(
                kind="tile",
                wall_ns=begin * NS + 10000,
                cpu_ns=2000,
                data=dict(level=6, tile=0, points=len(points), selected=[prop]),
            )
        )
        energy = Decimal("2.5") - 3 * (Decimal(x) ** 2 + Decimal(y) ** 2)
        root = dict(
            vx=str(x),
            vy=str(y),
            T="12",
            T_star=str(12 * energy * energy.sqrt()),
            sides=["0.6", "0.8"],
            minimum=0.1,
            brake="1e-34",
            closure="1e-24",
        )
        rows.append(
            dict(
                kind="result",
                wall_ns=end * NS + NS // 2,
                cpu_ns=50 + int(cpu * NS),
                data=dict(status="pass", proposal=copy.deepcopy(prop), root=root),
            )
        )
        logs[arm + ".jsonl"] = rows
    return logs


class AuditTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)
        self.logs = fixture()

    def write(self):
        for file, rows in self.logs.items():
            text = (
                "".join(json.dumps(r) + "\n" for r in rows)
                if file.endswith(".jsonl")
                else json.dumps(rows)
            )
            (self.path / file).write_text(text)

    def audit(self, **kwargs):
        self.write()
        return analysis.evaluate(self.path, **kwargs)

    def test_cuts_and_cpu(self):
        d = self.audit(seconds=[1], cpu=[1.2])
        self.assertEqual(d["common_completed_tiles"], 1)
        self.assertEqual(d["matched_tiles"]["sofia"]["sites"], 29)
        self.assertEqual(d["matched_tiles"]["trisolaris"]["centres"], 19)
        self.assertEqual(d["by_cpu_s"][0]["sofia"]["distinct"], 1)
        self.assertEqual(d["by_cpu_s"][1]["cut_s"], 1.2)
        self.assertEqual(d["by_cpu_s"][-1]["trisolaris"]["distinct"], 1)
        self.assertEqual(d["discoveries"]["sofia"], [dict(elapsed_s=1.5, cpu_s=1)])
        self.assertEqual(d["by_cpu_s"][0]["trisolaris"]["distinct"], 0)
        cuts = {row["cut_s"]: row for row in d["by_elapsed_s"]}
        self.assertEqual(cuts[1]["trisolaris"]["pending"], 1)
        self.assertEqual(cuts[2]["trisolaris"]["distinct"], 1)
        self.assertEqual(d["matches_by_tolerance"]["1e-10"]["shared"], 1)
        self.assertEqual(d["clock"]["stopped_cpu_s"]["sofia"], 1.8)
        with self.assertRaisesRegex(ValueError, "CPU cut"):
            self.audit(cpu=[2])

    def test_censoring_and_power(self):
        for slot in self.logs["slots.jsonl"]:
            del slot["cpu_s"]
        self.logs["slots.jsonl"][0]["power"] = "Battery Power"
        self.logs["sofia.jsonl"].pop()
        self.write()
        with (self.path / "sofia.jsonl").open("ab") as f:
            f.write(b'{"kind"')
        d = analysis.evaluate(self.path)
        self.assertIsNone(d["clock"]["stopped_cpu_s"]["sofia"])
        self.assertEqual(d["clock"]["power_samples"]["battery"], 1)
        self.assertEqual(d["common_completed_tiles"], 0)
        self.assertEqual(d["exclusions"]["sofia"]["unterminated_bytes"], 7)
        self.assertEqual(d["by_elapsed_s"][-1]["sofia"]["pending"], 1)

    def test_deadline_overrun(self):
        s = self.logs["slots.jsonl"][-1]
        s["stop"] += 100
        s["elapsed_ns"] += 100
        self.logs["finished.json"]["totals"][0] += 100
        row = self.logs["sofia.jsonl"][-1]
        row["wall_ns"] = s["stop"] - 1
        result = self.audit()
        self.assertEqual(result["exclusions"]["sofia"]["after_budget"], 1)
        self.assertEqual(result["by_elapsed_s"][-1]["sofia"]["distinct"], 0)
        row["wall_ns"] = s["stop"] - 100
        self.assertEqual(self.audit()["by_elapsed_s"][-1]["sofia"]["distinct"], 1)

    def test_malformed_schedule(self):
        self.logs["slots.jsonl"][2]["start"] -= 3
        with self.assertRaisesRegex(ValueError, "Overlapping"):
            self.audit()

    def test_excluded_run(self):
        del self.logs["finished.json"]
        with self.assertRaisesRegex(ValueError, "Incomplete or excluded"):
            self.audit()

    def test_bad_root(self):
        row = self.logs["sofia.jsonl"][-1]["data"]["root"]
        for key, value in [
            ("T_star", "50"),
            ("closure", "1e-18"),
            ("brake", "-1e-42"),
            ("sides", ["0.2", "0.2"]),
        ]:
            keep = row[key]
            row[key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                self.audit()
            row[key] = keep

    def test_changed_grid(self):
        self.logs["trisolaris.jsonl"][1]["data"]["i"] += 1
        with self.assertRaisesRegex(ValueError, "grid cell"):
            self.audit()

    def test_changed_proposal(self):
        self.logs["sofia.jsonl"][-2]["data"]["selected"][0]["time"] = 3.5
        with self.assertRaisesRegex(ValueError, "proposals"):
            self.audit()

    def test_unordered_cpu(self):
        self.logs["trisolaris.jsonl"][-1]["cpu_ns"] = 40
        with self.assertRaisesRegex(ValueError, "worker event"):
            self.audit()


if __name__ == "__main__":
    unittest.main()
