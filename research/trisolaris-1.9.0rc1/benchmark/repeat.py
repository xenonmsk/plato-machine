"""Compare two paired experiments only on input-matched recorded work."""

import argparse
import json
from pathlib import Path

from score import ARMS, check, completed_tiles, extract, load, records, score


def segment(folder, arm):
    rows = extract(
        folder,
        arm,
        list(records(folder / "slots.jsonl")),
        load(folder / "finished.json")["target"],
    )
    return rows, completed_tiles(rows)


def compare(old, new):
    prior, _ = score(old)
    current, _ = score(new)
    check(
        prior["workers"] == current["workers"]
        and prior["matched_seconds"] == current["matched_seconds"],
        "Different budgets",
    )
    a, b = [load(p / "config.json") for p in (old, new)]
    for field in ("background", "seconds", "rounds", "machine"):
        check(a[field] == b[field], f"Different {field}")
    result = {}
    for arm in ARMS:
        (x, xc), (y, yc) = (segment(p, arm) for p in (old, new))
        tiles = min(len(xc), len(yc))
        check(tiles > 0, "No common finished tile")
        clocks = []
        for run, ends in [(x, xc), (y, yc)]:
            last = run[ends[tiles - 1] - 1]
            clocks.append(dict(wall_s=last["elapsed_ns"] / 1e9, cpu_s=last["cpu_ns"] / 1e9))
        if xc[tiles - 1] != yc[tiles - 1]:
            raise ValueError("Different event count on the common tiles")
        counts = {}
        same = 0
        changes = []
        for i, (left, right) in enumerate(zip(x, y)):
            for field in ("kind", "data"):
                if left[field] != right[field]:
                    changes.append(dict(position=i + 1, kind=left["kind"], field=field))
                    break
            else:
                same += 1
            if i < xc[tiles - 1]:
                counts[left["kind"]] = counts.get(left["kind"], 0) + 1
        result[arm] = dict(
            identical_rows=same,
            shared_rows=min(len(x), len(y)),
            differences=changes,
            common_complete_tiles=tiles,
            common_events=counts,
            old=clocks[0],
            new=clocks[1],
            wall_ratio=clocks[0]["wall_s"] / clocks[1]["wall_s"],
            cpu_ratio=clocks[0]["cpu_s"] / clocks[1]["cpu_s"],
        )
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("previous", type=Path)
    ap.add_argument("current", type=Path)
    args = ap.parse_args()
    print(json.dumps(compare(args.previous, args.current), indent=2))
