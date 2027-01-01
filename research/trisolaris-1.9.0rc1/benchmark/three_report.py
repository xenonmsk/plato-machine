"""Reconcile logged scores, independent checks and the optional Cartesian audit.

Produce an offline report and CSV tables from a completed protocol 3 trial.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path

from score import check, records, same
from three_audit import evaluate
from three_score import ARMS, score


def reconcile(folder, audit=None):
    summary, roots = score(folder)
    independent = evaluate(folder)
    overlap = independent["matches_by_tolerance"]["1e-10"]
    check(
        summary["union"] == overlap["union"] and summary["pairwise"] == overlap["pairwise"],
        "Methods disagree on common roots",
    )
    check(
        summary["common_complete_tiles"] == independent["common_completed_tiles"],
        "Tile count mismatch",
    )
    solutions = []
    aggregate = []
    for arm in ARMS:
        counts = summary["by_time"][arm]
        check(counts["distinct"] == overlap[arm], "Wrong count")
        check(
            counts["solver_outcomes"]
            == independent["corrections"][arm]["logged_solver_outcomes"],
            "Unbalanced fallback accounting",
        )
        for scope, other in (
            (counts, independent["by_elapsed_s"][-1][arm]),
            (summary["common_prefix"][arm], independent["matched_tiles"][arm]),
        ):
            for source, key in [
                ("cells", "sites"),
                ("central_grid_visits", "centres"),
                ("completed", "attempts"),
                ("passed", "passes"),
                ("distinct", "distinct"),
                ("unfinished", "pending"),
            ]:
                check(scope[source] == other[key], "Inconsistent " + source)
        n = len(roots[arm])
        controls = (
            list(records(audit / f"{arm}-audit.jsonl")) if audit else [{} for _ in range(n)]
        )
        times = independent["discoveries"][arm]
        for i, (root, entry, test) in enumerate(
            zip(roots[arm], times, controls, strict=True), 1
        ):
            check(counts["first_seen_seconds"][i - 1] == entry["elapsed_s"], "Wrong timestamp")
            if audit:
                digest = hashlib.sha256(json.dumps(root, sort_keys=True).encode()).hexdigest()
                check(
                    test["index"] == i and test["root_sha256"] == digest, "Mismatched control"
                )
                if test["confirmed"]:
                    check(
                        [r["working_digits"] for r in test["runs"]] == [52, 76],
                        "Wrong Cartesian precisions",
                    )
            matches = [k for k, x in enumerate(aggregate, 1) if same(root, x)]
            check(len(matches) <= 1, "Ambiguous group")
            if not matches:
                aggregate.append(root)
            tag = matches[0] if matches else len(aggregate)
            ref = test.get("reference", {})
            solutions.append(
                dict(
                    group=tag,
                    arm=arm,
                    index=i,
                    elapsed_s=entry["elapsed_s"],
                    cpu_s=entry["cpu_s"],
                    route="inertia" if entry["route"] else "speed",
                    fallback=entry["fallback"],
                    audit=test.get("confirmed"),
                    sofia_row=ref.get("closest") if ref.get("matched") else None,
                    **{k: root[k] for k in ("vx", "vy", "T", "T_star", "brake", "closure")},
                )
            )
    check(len(aggregate) == summary["union"], "Mismatched union")
    return dict(scores=summary, control=independent, solutions=solutions, arms=ARMS)


def build(folder, audit, out):
    result = reconcile(folder, audit)
    out.mkdir()
    with (out / "solutions.csv").open("x", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames="group arm index elapsed_s cpu_s route fallback audit sofia_row vx vy T T_star brake closure".split(),
        )
        writer.writeheader()
        writer.writerows(result["solutions"])
    rows = []
    for scope in ("by_elapsed_s", "by_cpu_s"):
        for cut in result["control"][scope]:
            for arm in ARMS:
                rows.append(dict(budget=scope, seconds=cut["cut_s"], arm=arm, **cut[arm]))
    with (out / "budgets.csv").open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    data = json.dumps(result, ensure_ascii=True, allow_nan=False).replace("<", "\\u003c")
    src = Path(__file__).with_name("three_report.html").read_text()
    check(src.count("/*DATA*/null") == 1, "Unexpected template")
    (out / "index.html").write_text(src.replace("/*DATA*/null", data))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("-o", "--output", type=Path, required=True)
    p.add_argument("--audit", type=Path)
    a = p.parse_args()
    build(a.folder, a.audit, a.output)
