"""Measure search exposure to a local velocity catalogue after the timing window.

The trust radius is a necessary condition on the initial guess. A nearby
proposal need not converge to the selected reference. No completeness or
non-existence evidence follows from an empty cell.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from decimal import Decimal as D
from fractions import Fraction
from pathlib import Path

from score import ARMS, NANO, check, completed_tiles, extract, load, records, score

S = 1 << 60
# The displacement test uses binary64 hypot with a 0.06 cap. A successful
# match may move either component by 1e-15. Include arithmetic slack and
# two grid units for the integer indexing. Keep boundary cases in reach.
RADIUS = (6000000000001 * S + 10**14 - 1) // 10**14 + 2


def xy(p):
    return (3 * p["i"] * (S >> p["level"]), 3 * p["j"] * (S >> p["level"]))


def point(p):
    return tuple(int(Fraction(p[n]) * S) for n in ("vx", "vy"))


class Nearby:
    def __init__(self, points):
        self.bins = defaultdict(list)
        for x, y in set(points):
            self.bins[x // RADIUS, y // RADIUS].append((x, y))

    def includes(self, p):
        x, y = p
        a, b = x // RADIUS, y // RADIUS
        for i in (a - 1, a, a + 1):
            for j in (b - 1, b, b + 1):
                for u, v in self.bins.get((i, j), ()):
                    if (x - u) ** 2 + (y - v) ** 2 <= RADIUS**2:
                        return True
        return False


def references(raw):
    table = []
    for i, line in enumerate(raw.decode("utf-8-sig").splitlines(), 1):
        u, v, t, ts = map(D, line.split())
        check(all(x.is_finite() and x > 0 for x in (u, v, t, ts)), "Invalid velocity catalogue")
        check(6 * (u * u + v * v) < 5 and t > 4 and ts < 120, "Outside the benchmark domain")
        table.append(dict(index=i, vx=u, vy=v, T=t, T_star=ts))
    check(table, "Empty velocity catalogue")
    return table


def classify(p, near_runs, near_selected, near_scans, near_all):
    if near_runs.includes(p):
        return "near_completed_trial"
    if near_selected.includes(p):
        return "near_pending_trial_only"
    if near_scans.includes(p):
        return "near_scanned_site_only"
    if near_all.includes(p):
        return "near_failed_site_only"
    return "outside_logged_sites"


def matches(refs, w):
    x, y, t = map(D, (w["vx"], w["vy"], w["T"]))
    return [
        q["index"]
        for q in refs
        if max(abs(x - q["vx"]), abs(y - q["vy"]), abs(q["T"] / t - 1)) < D("1e-15")
    ]


def analyze(events, refs, controls):
    scanned, selected, outcomes = {}, Counter(), defaultdict(list)
    matched = set()
    ambiguities = []
    roots = []
    i = 0
    for e in events:
        tag, row = e["kind"], e["data"]
        if tag == "cell":
            scanned[xy(row)] = "error" not in row
        if tag == "tile":
            selected.update(xy(p) for p in row["selected"])
        if tag == "result":
            p = xy(row["proposal"])
            outcomes[p].append(row["status"])
            if row["status"] == "pass" and "duplicate_of" not in row:
                check(
                    i < len(controls) and controls[i]["index"] == i + 1,
                    "Unmatched audit record",
                )
                control = controls[i]
                i += 1
                if control["confirmed"]:
                    ids = matches(refs, row["root"])
                    if len(ids) == 1:
                        matched.update(ids)
                    else:
                        ambiguities.append(dict(logged_index=i, possible_rows=ids))
                    roots.append(
                        [*[float(row["root"][k]) for k in ("vx", "vy", "T_star")], ids]
                    )
    check(all(len(outcomes[p]) <= selected[p] for p in list(outcomes)), "Unexpected outcome")
    grid = (
        Nearby(outcomes),
        Nearby(selected),
        Nearby(p for p, v in scanned.items() if v),
        Nearby(scanned),
    )
    counts = Counter()
    rows = {}
    bands = defaultdict(Counter)
    for ref in refs:
        label = classify(point(ref), *grid)
        if ref["index"] in matched:
            check(label == "near_completed_trial", "Match outside trust radius")
            label = "recovered"
        counts[label] += 1
        bands[str(int(ref["T_star"] // 20) * 20)][label] += 1
        rows[ref["index"]] = label
    sites = []
    for key, ok in sorted(scanned.items()):
        done = outcomes.get(key, [])
        accepted = done.count("pass")
        sites.append([key[0] / S, key[1] / S, int(ok), selected[key], len(done), accepted])
    return dict(
        counts=dict(counts),
        bands=dict(bands),
        rows=rows,
        ambiguous=ambiguities,
        sites=sites,
        roots=roots,
        distinct_records=i,
    )


def build(folder, audit, path, out):
    total, roots = score(folder)
    check(total["status"] == "complete", "Expected a completed timed trial")
    raw = path.read_bytes()
    table = references(raw)
    match_hash = hashlib.sha256(raw).hexdigest()
    summary = load(audit / "summary.json")
    check(summary.get("reference_sha256") == match_hash, "Use the reference from the audit")
    slots = list(records(folder / "slots.jsonl"))
    target = load(folder / "finished.json")["target"]
    data = dict(full={}, common={})
    for arm in ARMS:
        controls = list(records(audit / f"{arm}-audit.jsonl"))
        check(len(controls) == len(roots[arm]), "Wrong audit dimensions")
        events = extract(folder, arm, slots, target)
        stops = completed_tiles(events)
        n = total["common_complete_tiles"]
        data["full"][arm] = analyze(events, table, controls)
        check(data["full"][arm]["distinct_records"] == len(controls), "Wrong count")
        data["common"][arm] = analyze(events[: stops[n - 1]] if n else [], table, controls)
    info = dict(
        seconds=target / NANO, common_tiles=n, reference_sha256=match_hash, rows=len(table)
    )
    out.mkdir()
    with (out / "exposure.csv").open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        columns = [(cut, arm) for cut in data for arm in ARMS]
        writer.writerow(["reference_row", *[f"{c}_{arm}" for c, arm in columns]])
        for i in range(1, len(table) + 1):
            writer.writerow([i, *[data[c][arm]["rows"][i] for c, arm in columns]])
    for group in data.values():
        for record in group.values():
            del record["rows"]
    payload = json.dumps(dict(info=info, views=data), allow_nan=False, separators=(",", ":"))
    (out / "exposure.json").write_text(payload + "\n")
    template = Path(__file__).with_name("reach.html").read_text()
    (out / "index.html").write_text(
        template.replace("/*EXPOSURE*/null", payload.replace("<", "\\u003c")), encoding="utf-8"
    )
    return {cut: {arm: d["counts"] for arm, d in arms.items()} for cut, arms in data.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("audit", type=Path)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(build(args.run, args.audit, args.reference, args.output), indent=2))
