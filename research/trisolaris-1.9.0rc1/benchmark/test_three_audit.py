"""Synthetic clock, pairing and boundary controls. No trajectory data required."""

import copy
import json
import tempfile
import unittest
from decimal import Decimal as D
from pathlib import Path

if __package__:
    from . import three_audit as audit
else:
    import three_audit as audit

NS = 10**9


def schedule():
    slots = []
    arms = ["sofia", "trisolaris", "hybrid"]
    config = dict(rounds=5, seconds=30, arms=arms, power="Battery Power", workers=2)
    used = [0, 0, 0]
    for k, m in enumerate([0, 1, 2, 1, 2, 0, 2, 0, 1, 2, 1, 0, 1, 0, 2, 0, 2, 1] * 5):
        used[m] += 30
        start = (31 * k + 1) * NS
        slots.append(
            dict(
                slot=k,
                arm=arms[m],
                start=start,
                stop=start + 30 * NS,
                elapsed_ns=used[m] * NS,
                cpu_s=used[m] * (0.5 + 0.25 * m),
                power="AC Power",
            )
        )
    return {
        "config.json": config,
        "slots.jsonl": slots,
        "finished.json": dict(totals=[900 * NS] * 3, target=900 * NS),
    }


def fixture():
    logs = schedule()
    # First tile on level 9. Three x columns, one row of context either side.
    x, y = 303 / 512, 123 / 512
    energy = D("2.5") - 3 * (D(x) ** 2 + D(y) ** 2)
    root = dict(
        vx=str(x),
        vy=str(y),
        T="12",
        T_star=str(12 * energy * energy.sqrt()),
        brake="1e-43",
        closure="1e-25",
        minimum=0.1,
        sides=["0.6", "0.9"],
    )
    proposal = dict(x=x, y=y, i=101, j=41, level=9, time=3.0, speed=0.2, peak=0)
    for first in logs["slots.jsonl"][:3]:
        arm, origin = first["arm"], first["start"]
        rows = [dict(kind="ready", data=dict(method=arm, workers=2), wall_ns=100, cpu_ns=15)]
        for i in range(101, 104):
            for j in range(40, 50):
                speed = 0.2 if (i, j) == (101, 41) else 1
                d = dict(i=i, j=j, level=9, steps=100, clearance=0.1, events=[[3.0, speed]])
                if arm != "sofia":
                    d["events"] = [[3.01, speed]]
                if arm == "hybrid":
                    d["valley"] = [[3.0, speed]]
                rows.append(
                    dict(
                        kind="cell", data=d, wall_ns=origin + len(rows), cpu_ns=100 + len(rows)
                    )
                )
        p = proposal.copy()
        if arm != "sofia":
            p.update(peak=1, time=3.01)
        if arm == "hybrid":
            p["fallback"] = proposal.copy()
        rows.append(
            dict(
                kind="tile",
                wall_ns=origin + NS,
                cpu_ns=1500,
                data=dict(level=9, tile=0, points=24, selected=[p]),
            )
        )
        d = dict(
            status="pass",
            root=copy.deepcopy(root),
            proposal=copy.deepcopy(p),
            route=int(arm == "trisolaris"),
        )
        if arm == "hybrid":
            d["first_rejection"] = "outside_region"
        rows.append(
            dict(
                kind="result",
                data=d,
                wall_ns=origin + 15 * NS,
                cpu_ns=15 + (5 + first["slot"]) * NS,
            )
        )
        logs[arm + ".jsonl"] = rows
    return logs


class ThreeWay(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.logs = fixture()

    def write(self):
        for filename, data in self.logs.items():
            text = (
                "".join(json.dumps(row) + "\n" for row in data)
                if filename.endswith(".jsonl")
                else json.dumps(data)
            )
            (self.folder / filename).write_text(text)

    def audit(self, **opts):
        self.write()
        return audit.evaluate(self.folder, **opts)

    def test_score_cuts(self):
        report = self.audit(seconds=[12], cpu=[6.5])
        self.assertEqual(report["clock"]["power_samples"], dict(ac=90, battery=1))
        self.assertEqual(report["shared_scan_prefix"], 30)
        self.assertEqual(report["common_completed_tiles"], 1)
        self.assertEqual(report["matched_tiles"]["hybrid"]["sites"], 30)
        self.assertEqual(report["matched_tiles"]["hybrid"]["centres"], 24)
        self.assertEqual(report["corrections"]["hybrid"]["triggered_fallbacks"], 1)
        self.assertEqual(report["corrections"]["hybrid"]["logged_solver_outcomes"], 2)
        for counts in report["matches_by_tolerance"].values():
            self.assertEqual(counts["union"], 1)
            self.assertEqual(counts["shared_by_all"], 1)
        by_time = {r["cut_s"]: r for r in report["by_elapsed_s"]}
        self.assertEqual(by_time[12]["hybrid"]["pending"], 1)
        self.assertEqual(by_time[900]["hybrid"]["distinct"], 1)
        by_cpu = {r["cut_s"]: r for r in report["by_cpu_s"]}
        self.assertEqual(by_cpu[6.5]["hybrid"]["distinct"], 0)
        self.assertEqual(by_cpu[6.5]["trisolaris"]["distinct"], 1)
        self.assertEqual(by_cpu[450]["hybrid"]["distinct"], 1)
        with self.assertRaisesRegex(ValueError, "CPU cut"):
            self.audit(cpu=[451])

    def test_schedule(self):
        slots = self.logs["slots.jsonl"]
        slots[0]["stop"] += 500
        for s in slots:
            if s["arm"] == "sofia":
                s["elapsed_ns"] += 500
                last = s
        last["stop"] -= 500
        last["elapsed_ns"] -= 500
        self.assertEqual(self.audit()["clock"]["allocated_s"]["sofia"], 900.0)
        slots[1]["start"] = slots[0]["stop"] - 1
        with self.assertRaisesRegex(ValueError, "Overlapping"):
            self.audit()

    def test_wrong_order_and_incomplete(self):
        self.logs["slots.jsonl"][4]["arm"] = "sofia"
        with self.assertRaisesRegex(ValueError, "slot order"):
            self.audit()
        self.logs["slots.jsonl"].pop()
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            self.audit()

    def test_bad_clock(self):
        row = self.logs["sofia.jsonl"][-1]
        row["cpu_ns"] = 1
        with self.assertRaisesRegex(ValueError, "Nonmonotone"):
            self.audit()
        row["cpu_ns"] = 18 * NS
        with self.assertRaisesRegex(ValueError, "Inconsistent CPU"):
            self.audit()
        row["wall_ns"] = 32 * NS
        with self.assertRaisesRegex(ValueError, "outside active"):
            self.audit()

    def test_censoring(self):
        self.logs["sofia.jsonl"].pop()
        self.write()
        with (self.folder / "sofia.jsonl").open("ab") as f:
            f.write(b'{"partial"')
        report = audit.evaluate(self.folder)
        self.assertEqual(report["exclusions"]["sofia"]["unterminated_bytes"], 10)
        self.assertEqual(report["by_elapsed_s"][-1]["sofia"]["pending"], 1)
        self.assertEqual(report["common_completed_tiles"], 0)

    def test_final_nanosecond(self):
        s = self.logs["slots.jsonl"][-1]
        s["stop"] += 200
        s["elapsed_ns"] += 200
        arm = s["arm"]
        idx = self.logs["config.json"]["arms"].index(arm)
        self.logs["finished.json"]["totals"][idx] += 200
        result = self.logs[arm + ".jsonl"][-1]
        result["wall_ns"] = s["stop"] - 199
        result["cpu_ns"] = 15 + int(s["cpu_s"] * NS)
        report = self.audit()
        self.assertEqual(report["exclusions"][arm]["after_budget"], 1)
        self.assertEqual(report["by_elapsed_s"][-1][arm]["distinct"], 0)
        result["wall_ns"] -= 1
        self.assertEqual(self.audit()["by_elapsed_s"][-1][arm]["distinct"], 1)

    def test_wrong_route(self):
        self.logs["hybrid.jsonl"][-1]["data"]["route"] = 1
        with self.assertRaisesRegex(ValueError, "route"):
            self.audit()

    def test_both_routes_rejected(self):
        data = self.logs["hybrid.jsonl"][-1]["data"]
        del data["root"]
        data.update(status="reject", reason="no_descent")
        report = self.audit()
        counts = report["corrections"]["hybrid"]
        self.assertEqual(counts["logged_rejections"], dict(outside_region=1, no_descent=1))
        self.assertEqual(report["by_elapsed_s"][-1]["hybrid"]["distinct"], 0)
        data.pop("first_rejection")
        data["route"] = 1
        with self.assertRaisesRegex(ValueError, "omitted its fallback"):
            self.audit()

    def test_duplicate_marker(self):
        self.logs["trisolaris.jsonl"][-1]["data"]["duplicate_of"] = 0
        with self.assertRaisesRegex(ValueError, "grouping"):
            self.audit()

    def test_missing_finish(self):
        del self.logs["finished.json"]
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            self.audit()

    def test_grid_integrity(self):
        self.logs["hybrid.jsonl"][1]["data"]["valley"][0][0] = 5
        with self.assertRaisesRegex(ValueError, "valley"):
            self.audit()
        self.logs["sofia.jsonl"][1]["data"]["i"] = 100
        with self.assertRaisesRegex(ValueError, "grid location"):
            self.audit()

    def test_order(self):
        self.logs["hybrid.jsonl"][-2]["data"]["selected"][0]["fallback"]["time"] = 5
        with self.assertRaisesRegex(ValueError, "pairing"):
            self.audit()
        self.logs["sofia.jsonl"][-1]["data"]["proposal"]["speed"] = 0.3
        with self.assertRaisesRegex(ValueError, "attached"):
            self.audit()

    def test_root_gates(self):
        root = self.logs["sofia.jsonl"][-1]["data"]["root"]
        for key, invalid in (
            ("vx", 150 / 256),
            ("vx", 156 / 256),
            ("vy", 54 / 256),
            ("vy", 171 / 256),
            ("T_star", "120"),
            ("T_star", "90"),
            ("closure", "1e-18"),
            ("brake", "1e-32"),
            ("brake", "-1e-38"),
            ("minimum", 1e-9),
        ):
            original = root[key]
            root[key] = invalid
            with self.subTest(key=key, invalid=invalid), self.assertRaises(ValueError) as exc:
                self.audit()
            if key in {"vx", "vy"}:
                self.assertIn("rectangle", str(exc.exception))
            root[key] = original

    def test_tolerance_sensitivity(self):
        root = self.logs["hybrid.jsonl"][-1]["data"]["root"]
        root["sides"][0] = "0.60000000004"
        counts = self.audit()["matches_by_tolerance"]
        self.assertEqual(counts["1e-12"]["union"], 2)
        self.assertEqual(counts["1e-12"]["exclusive"]["hybrid"], 1)
        self.assertEqual(counts["1e-10"]["union"], 1)
        self.assertEqual(counts["1e-8"]["shared_by_all"], 1)

    def test_pairing_and_tried(self):
        grid = {
            (101, 41): dict(
                i=101, j=41, events=[[2.95, 0.18], [3.05, 0.1]], valley=[[3.0, 0.11]]
            )
        }
        tried = set()
        args = ("hybrid", 9, list(grid), grid, tried)
        queue = audit.candidates(*args)
        self.assertEqual([p["peak"] for p in queue], [2, 1])
        self.assertEqual(queue[1]["fallback"]["peak"], 0)
        self.assertEqual(audit.candidates(*args), [])
        tried.clear()
        grid[101, 41]["valley"][0][0] = 4
        self.assertEqual([p["peak"] for p in audit.candidates(*args)], [2, 0, 1])


if __name__ == "__main__":
    unittest.main()
