"""Recover time-limited scores without importing either integrator."""

import argparse
import hashlib
import json
from collections import Counter
from decimal import Decimal as D
from pathlib import Path

ARMS = ("sofia", "trisolaris")
NANO = 1_000_000_000


def check(ok, explanation):
    if not ok:
        raise ValueError(explanation)


def load(path):
    return json.loads(path.read_bytes())


def records(path):
    with path.open("rb") as lines:
        for line in lines:
            if line.endswith(b"\n"):
                yield json.loads(line)


def same(a, b):
    return abs(D(a["T_star"]) / D(b["T_star"]) - 1) < D("1e-10") and max(
        abs(D(x) - D(y)) for x, y in zip(a["sides"], b["sides"], strict=True)
    ) < D("1e-10")


def extract(folder, arm, slots, budget):
    windows = [s for s in slots if s["arm"] == arm]
    k = 0
    ready = None
    accepted = []
    for row in records(folder / f"{arm}.jsonl"):
        if row["kind"] == "ready":
            check(ready is None and row["data"]["method"] == arm, "Wrong process")
            ready = row
            continue
        while k < len(windows) and row["wall_ns"] > windows[k]["stop"]:
            k += 1
        if k == len(windows):
            break
        w = windows[k]
        check(row["wall_ns"] >= w["start"], "Record outside its scheduled slot")
        elapsed = w["elapsed_ns"] - (w["stop"] - row["wall_ns"])
        if elapsed > budget:
            break
        row["elapsed_ns"] = elapsed
        row["cpu_ns"] -= ready["cpu_ns"]
        accepted.append(row)
    return accepted


def summarize(events):
    kinds = Counter()
    rejections = Counter()
    blocked = Counter()
    roots = []
    duplicates = 0
    attempts = 0
    tiles = []
    elapsed = []
    levels = []
    centers = 0
    for index, record in enumerate(events):
        tag = record["kind"]
        d = record["data"]
        kinds[tag] += 1
        if tag == "cell" and "error" in d:
            blocked[d["error"]] += 1
        if tag == "tile":
            attempts += len(d["selected"])
            centers += d["points"]
            tiles.append((d["level"], d["tile"]))
        if tag == "complete_level":
            levels.append(d)
        if tag != "result":
            continue
        if d["status"] == "reject":
            rejections[d["reason"]] += 1
            continue
        root = d["root"]
        check(
            D(root["brake"]) < D("1e-32")
            and D(root["closure"]) < D("1e-18")
            and 0 < D(root["T_star"]) < 120,
            "Root does not meet the stated tolerance",
        )
        duplicate = next((i for i, a in enumerate(roots) if same(a, root)), None)
        check(duplicate == d.get("duplicate_of"), "Root grouping disagreement")
        if duplicate is not None:
            duplicates += 1
        else:
            roots.append(root)
            elapsed.append(record["elapsed_ns"] / NANO)
    summary = dict(
        cells=kinds["cell"],
        failed_cells=sum(blocked.values()),
        failures=dict(blocked),
        central_grid_visits=centers,
        scheduled=attempts,
        completed=kinds["result"],
        unfinished=attempts - kinds["result"],
        rejected=dict(rejections),
        passed=len(roots) + duplicates,
        repeats=duplicates,
        distinct=len(roots),
        first_seen_seconds=elapsed,
        finished_levels=levels,
        through_last_record_cpu_seconds=events[-1]["cpu_ns"] / NANO if events else 0,
    )
    return summary, roots, tiles


def completed_tiles(events):
    # Completed tiles include all emitted Newton results. Record output order
    # is deterministic, including in the multi-worker queue.
    lengths = []
    pending = None
    for i, record in enumerate(events):
        if record["kind"] == "tile":
            check(pending is None, "Incomplete prior tile")
            pending = len(record["data"]["selected"])
        if record["kind"] == "result":
            check(pending is not None and pending > 0, "Unscheduled candidate")
            pending -= 1
        if pending == 0:
            lengths.append(i + 1)
            pending = None
    return lengths


def score(folder, seconds=None, provisional=False):
    config = load(folder / "config.json")
    if tuple(config.get("arms", ARMS)) != ARMS:
        from three_score import score as three_scores

        return three_scores(folder, seconds, provisional)
    slots = list(records(folder / "slots.jsonl"))
    done = (folder / "finished.json").exists()
    check(provisional or done, "Unfinished run")
    full = 2 * config["seconds"] * config["rounds"] * NANO
    used = {name: 0 for name in ARMS}
    previous = 0
    for k, s in enumerate(slots):
        name = ARMS[(0, 1, 1, 0)[k % 4]]
        check(
            s["slot"] == k and s["arm"] == name and previous <= s["start"] < s["stop"],
            "Invalid slot order or overlap",
        )
        used[name] += s["stop"] - s["start"]
        check(used[name] == s["elapsed_ns"], "Clock sum mismatch")
        previous = s["stop"]
    if done:
        check(min(used.values()) >= full and len(slots) == 4 * config["rounds"], "Short run")
    budget = min(full, min(used.values()))
    if seconds is not None:
        check(0 < seconds * NANO <= budget, "Outside measured time")
        budget = int(seconds * NANO)
    logs = [extract(folder, n, slots, budget) for n in ARMS]
    both = [summarize(rows) for rows in logs]
    lengths = [completed_tiles(rows) for rows in logs]
    common = min(map(len, lengths))
    check(both[0][2][:common] == both[1][2][:common], "Different grid sequence")
    matched = [
        summarize(rows[: sizes[common - 1]]) if common else summarize([])
        for rows, sizes in zip(logs, lengths)
    ]
    cells = [
        [
            (r["data"]["level"], r["data"]["i"], r["data"]["j"])
            for r in rows
            if r["kind"] == "cell"
        ]
        for rows in logs
    ]
    n = min(map(len, cells))
    check(cells[0][:n] == cells[1][:n], "Grid sites do not match")
    a, b = [data[1] for data in both]
    result = dict(
        status="complete" if done else "partial",
        matched_seconds=budget / NANO,
        workers=config["workers"],
        power_all_ac=all("AC Power" in s["power"] for s in slots),
        allocated_seconds={k: v / NANO for k, v in used.items()},
        shared_grid_sites=n,
        common_complete_tiles=common,
        shared_roots=sum(any(same(x, y) for y in b) for x in a),
        by_time={name: data[0] for name, data in zip(ARMS, both)},
        common_prefix={name: data[0] for name, data in zip(ARMS, matched)},
    )
    return result, dict(zip(ARMS, [a, b]))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder", type=Path)
    ap.add_argument("--partial", action="store_true")
    ap.add_argument("--seconds", type=float)
    ap.add_argument("-o", "--output", type=Path)
    args = ap.parse_args()
    summary, roots = score(args.folder, args.seconds, args.partial)
    print(json.dumps(summary, indent=2))
    if args.output:
        args.output.mkdir()
        for name, rows in roots.items():
            with (args.output / (name + ".jsonl")).open("x") as f:
                for row in rows:
                    print(json.dumps(row, sort_keys=True), file=f)
        (args.output / "score.json").write_text(json.dumps(summary, indent=2) + "\n")
        files = sorted(p for p in args.folder.iterdir() if p.is_file())
        (args.output / "source.sha256").write_text(
            "".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n" for p in files)
        )


if __name__ == "__main__":
    main()
