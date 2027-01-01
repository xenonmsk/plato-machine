"""Audit period drift and point separation in the two equal-mass data sets."""

import argparse
import csv
import json
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path

from finite import (
    Sources,
    absolute,
    additional_pair,
    classify,
    compare,
    load,
    midpoint,
    packing,
    pair_ratio,
    rationals,
    require,
    sign,
)


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def table(path, rows):
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def split(a, b):
    ratio = pair_ratio(a, b)
    unresolved = ratio is None
    return dict(
        parent=a.parent,
        m=a.m,
        ell=a.ell,
        first=a.name,
        second=b.name,
        order=compare(a, b),
        ratio_exact=[str(q) for q in ratio] if ratio else None,
        midpoint_approx=None if unresolved else midpoint(ratio),
        contains_four=None if unresolved else ratio[0] <= 4 <= ratio[1],
    )


def calculate(action=False):
    source = Sources()
    rows, points, parents, modes = load(source)
    extra = additional_pair(source, parents)
    stats, pairs = classify(rows)
    indices = {r.name: r for r in rows}
    split_pairs = [
        split(indices[p["first"]], indices[p["second"]]) for p in pairs if p["phase"] == "equal"
    ]
    pack = packing(points)
    finite = {}
    for p in parents:
        kids = [r for r in rows if r.parent == p]
        offsets = [absolute(v.shift) for v in kids]
        finite[p] = dict(
            parent=p,
            observations=len(kids),
            phase_fractions=len({r.phase for r in kids}),
            signs=sorted({sign(r.shift) for r in kids}),
            min_abs_shift_lower=str(min(v[0] for v in offsets)),
            max_abs_shift_upper=str(max(v[1] for v in offsets)),
        )
    resolved = [tuple(map(Q, p["ratio_exact"])) for p in split_pairs if p["ratio_exact"]]
    check_m = Counter()
    for p in pairs:
        a, b = indices[p["first"]], indices[p["second"]]
        if a.m != b.m:
            shorter, r = (a, b) if a.m < b.m else (b, a)
            larger_is_further = sign(
                (r.offset[0] - shorter.offset[1], r.offset[1] - shorter.offset[0])
            )
            check_m[larger_is_further] += 1
    stats.update(
        comparisons=len(pairs),
        parents_with_multiple_fractions=sum(p["phase_fractions"] > 1 for p in finite.values()),
        zero_or_mixed_sign_parents=[
            k for k, t in finite.items() if len(t["signs"]) > 1 or 0 in t["signs"]
        ],
        larger_m_larger_offset=check_m[1],
        larger_m_smaller_offset=check_m[-1],
        larger_m_unresolved=check_m[0],
        packed_boxes=len(pack["greedy"]),
        covering_lower_bounds=pack["scales"],
        sign_pairs=dict(
            count=len(split_pairs),
            resolved=len(resolved),
            min_lower_approx=float(min(v[0] for v in resolved)),
            max_upper_approx=float(max(v[1] for v in resolved)),
            containing_four=sum(a <= 4 <= b for a, b in resolved),
            within_5_percent=sum(Q("3.8") <= a and b <= Q("4.2") for a, b in resolved),
            extra=split(*extra),
        ),
    )
    data = {
        "summary.json": stats,
        "period-pairs.json": split_pairs,
        "exact.json": list(map(rationals, rows)),
        "controls.json": list(map(rationals, extra)),
        "packing.json": pack,
        "orders.csv": pairs,
        "parents.json": list(finite.values()),
        "inputs.json": source.hashes,
    }
    if action:
        from action import run

        modes, estimates, result = run(rows, extra, parents, modes)
        stats["model"] = result
        data.update({"modes.json": modes, "estimates.csv": estimates})
    return data


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-o", "--output", type=Path, required=True)
    p.add_argument(
        "--action", action="store_true", help="Also evaluate the numerical local action model"
    )
    opts = p.parse_args()
    require(not opts.output.exists(), "Choose a new output directory")
    data = calculate(opts.action)
    opts.output.mkdir()
    for path, obj in data.items():
        (table if path.endswith(".csv") else save)(opts.output / path, obj)
    print(json.dumps(data["summary.json"], indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
