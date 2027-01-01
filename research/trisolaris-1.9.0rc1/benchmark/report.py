"""Create a local HTML report from timing logs and post-run cross-checks."""

import argparse
import csv
import json
from pathlib import Path

from analysis import evaluate
from score import ARMS, check, records, score


def build(folder, audit, out):
    summary, roots = score(folder)
    check(summary["matched_seconds"] == 900, "Report requires a completed 15-minute run")
    audit_clock = evaluate(folder)
    cpu = audit_clock["clock"]["stopped_cpu_s"]
    same_cpu = audit_clock["by_cpu_s"][-1]
    audits = [list(records(audit / f"{n}-audit.jsonl")) for n in ARMS]
    times = []
    outcomes = []
    for i, arm in enumerate(ARMS):
        checks = audits[i]
        check(len(checks) == len(roots[arm]), "Missing audit records")
        times.append(summary["by_time"][arm]["first_seen_seconds"])
        for n, (root, r) in enumerate(zip(roots[arm], checks, strict=True)):
            check(r["index"] == n + 1, "Audit order")
            ref = r.get("reference", {})
            outcomes.append(
                dict(
                    arm=arm,
                    seconds=round(times[i][n], 3),
                    T_star=root["T_star"],
                    vx=root["vx"],
                    vy=root["vy"],
                    T=root["T"],
                    closure=root["closure"],
                    audit=r["confirmed"],
                    sofia_row=ref.get("closest") if ref.get("matched") else None,
                )
            )
    out.mkdir()
    with (out / "solutions.csv").open("x", newline="") as f:
        csvfile = csv.DictWriter(
            f, fieldnames="arm seconds T_star vx vy T closure audit sofia_row".split()
        )
        csvfile.writeheader()
        csvfile.writerows(outcomes)
    # Compute equal elapsed-time cuts from the external clock. Do not
    # interpolate a partial root or extrapolate a time-to-solution.
    cuts = []
    for seconds in range(0, 901, 30):
        values = []
        if seconds:
            info, _ = score(folder, seconds)
        for i, arm in enumerate(ARMS):
            s = info["by_time"][arm] if seconds else {}
            values.append(
                [
                    s.get("cells", 0),
                    s.get("completed", 0),
                    s.get("passed", 0),
                    s.get("distinct", 0),
                    sum(c["confirmed"] for t, c in zip(times[i], audits[i]) if t <= seconds),
                ]
            )
        cuts.append(values)
    prefix = summary["common_prefix"]
    payload = dict(
        cuts=cuts,
        records=outcomes,
        shared=summary["shared_roots"],
        tiles=summary["common_complete_tiles"],
        prefix=[
            [prefix[n][k] for k in ("cells", "completed", "distinct")]
            + [round(audit_clock["matched_tiles"][n]["last_event_s"], 2)]
            for n in ARMS
        ],
        cpu=[cpu[n] for n in ARMS],
        matched_cpu=[same_cpu[n]["distinct"] for n in ARMS],
        cpu_cut=same_cpu["cut_s"],
        workers=summary["workers"],
        background=json.loads((folder / "config.json").read_bytes())["background"],
    )
    source = Path(__file__).with_name("report.html").read_text()
    data = json.dumps(payload, allow_nan=False).replace("<", "\\u003c")
    (out / "index.html").write_text(source.replace("/*RESULTS*/null", data))
    with (out / "checkpoints.csv").open("x", newline="") as f:
        w = csv.writer(f)
        w.writerow(["seconds", "arm", "cells", "attempts", "passes", "distinct", "confirmed"])
        for i, pair in enumerate(cuts):
            for arm, values in zip(ARMS, pair):
                w.writerow([i * 30, arm, *values])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("logs", type=Path)
    p.add_argument("audit", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    build(args.logs, args.audit, args.out)
