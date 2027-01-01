"""Check the parent receipts, optionally repeating selected Euler flights."""

import argparse
import csv
import hashlib
import json
import sys
import tempfile
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parents[1] / "verification" / "arb_euler"))
from bridge import identify  # noqa: E402
from prove import PROFILES, matches_receipt, prove, read, require, unique  # noqa: E402


def parse(path):
    return json.loads(path.read_bytes(), object_pairs_hook=unique)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check(table=None, replay=None):
    meta = parse(ROOT / "summary.json")
    require(sha(ROOT.parent / "inputs.csv") == meta["inventory_sha256"], "Changed input index")
    if table:
        require(sha(table) == meta["source_sha256"], "Unexpected table")
    rows = list(csv.DictReader((ROOT / "summary.csv").open()))
    evidence = {}
    periods = []
    for row in rows:
        i = int(row["sofia_row"])
        require(i > 1 and i not in evidence, "Invalid parent")
        path = ROOT / f"S{i:04d}.json"
        p = parse(path)
        require(sha(path) == row["sha256"], "Changed parent witness")
        require(
            p["parameters"] == list(PROFILES[p["method"]])
            and p["status"] == "local_interval_inclusion",
            "Unexpected profile",
        )
        if table:
            triple, digest = read(table, i)
            require(
                digest == p["input_sha256"]
                and triple == [p["inputs"][k] for k in ("vx", "vy", "T")],
                "Mismatched parent",
            )
        result = p["result"]

        def bound(k):
            a, b = map(Q, result["enclosures"][k])
            require(a <= b, "Reversed endpoints")
            return a, b

        q = bound("contraction")[1] + bound("defect")[1] / Q(result["radius"])
        a, b = bound("normalized_bound")
        require(
            0 <= a <= q <= b < 1 and result["full_period_is_least"] is True,
            "Failed contraction",
        )
        require(
            bound("distance")[0] > 0 and bound("lever")[0] > 0 and bound("Dprime_upper")[1] < 0,
            "Insufficient geometry",
        )
        require(
            bound("trace")[0] > 8 and result["linear_stability"] == "unstable",
            "Trace criterion",
        )
        periods.append(bound("T_star"))
        evidence[i] = p
        if replay in ("all", str(i)):
            with tempfile.TemporaryDirectory() as td:
                data = Path(td) / "source.json"
                data.write_text(json.dumps(p["inputs"]))
                fresh = prove(data, profile=p["method"])
                require(fresh["result"] == result, "Reintegration changed the bounds")
                print("Replayed", i, flush=True)
    require(not replay or replay == "all" or int(replay) in evidence, "Unknown parent")
    children = Counter()
    for raw in (ROOT.parent / "candidates.jsonl").read_bytes().splitlines():
        item = json.loads(raw)
        i = int(item["id"].split("_")[0][1:])
        require(
            {k: float(y) for k, y in evidence[i]["inputs"].items()} == item["seed"],
            "Wrong Euler launch",
        )
        children[i] += 1
    require(
        children == Counter({int(row["sofia_row"]): int(row["children"]) for row in rows}),
        "Parent allocation",
    )
    gaps = [max(a - d, c - b) for (a, b), (c, d) in combinations(periods, 2)]
    require(
        len(gaps) == meta["distinct_pairs"] and min(gaps) == Q(meta["minimum_T_star_gap"]) > 0,
        "Parent periods",
    )
    controls = ROOT.parent / "controls"
    for i in (1, 68):
        name = f"S{i:04d}"
        euler = (ROOT if i == 68 else controls) / (name + ".json")
        old = controls / (name + ".cert.json")
        match = parse(controls / (name + ".match.json"))
        require(
            match["euler_sha256"] == sha(euler) and match["shooting_sha256"] == sha(old),
            "Changed identity input",
        )
        identity = identify(parse(euler), parse(old))
        require(
            identity["result"] == "same_normalized_orbit"
            and matches_receipt(identity, {k: match[k] for k in identity}),
            "Containment",
        )
    print(
        f"Checked {len(rows)} parents, {len(gaps)} period pairs and two cross-method identities."
    )
    if not replay:
        print("Stored bounds assumed. No new flow integration.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--table", type=Path)
    p.add_argument("--replay", metavar="ROW_OR_ALL")
    args = p.parse_args()
    check(args.table, args.replay)
