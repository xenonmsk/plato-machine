"""Separate normalized labelled periodic motions by full-orbit extrema."""

from __future__ import annotations

import argparse
import json
import re
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

from check import CREDIT, QUANTITIES, Box, bounds, check, require


def line(cells):
    return {key: Box(*pair) for key, pair in cells["minimum"].items()} | {
        "period": Box(*cells["period"])
    }


def difference(first, second):
    left, right = map(line, (first, second))
    signs = {}
    intervals = {}
    for key in QUANTITIES + ("period",):
        d = left[key] - right[key]
        signs[key] = -1 if d.hi < 0 else 1 if d.lo > 0 else 0
        intervals[key] = bounds(d)
    return dict(
        left_minus_right=intervals,
        strict_sign=signs,
        distinct_by_geometry=any(signs[k] for k in QUANTITIES),
        distinct_by_period=bool(signs["period"]),
        opposed_second_inertia=signs["second"] * signs["inertia"] == -1,
    )


def matrix(rows):
    require(len(rows) >= 2, "need at least two records")
    centers = set()
    for value in rows.values():
        require(
            value["energy"] == -1 and value["angular_momentum"] == 0,
            "different integral levels",
        )
        centers.add(tuple(Q(x) for x in value["mass_center"]))
    require(len(centers) == 1, "different ordered mass centres")
    centre = centers.pop()
    radii = [r["mass_radius_bits"] for r in rows.values()]
    common = max(radii) if all(radii) else 0
    comparisons = [
        dict(left=a, right=b, **difference(rows[a], rows[b])) for a, b in combinations(rows, 2)
    ]
    return dict(
        credit=CREDIT,
        format="trisolaris.approach-pairs.v1",
        energy=-1,
        mass_center=[str(v) for v in centre],
        common_mass_radius_bits=common,
        sign_convention="strict left minus right. Zero means unresolved.",
        comparisons=comparisons,
    )


def compare(pathsets):
    packets = {}
    for label, launch, receipt in pathsets:
        require(
            label not in packets and re.fullmatch(r"[A-Za-z0-9_.-]+", label),
            "duplicate or malformed name",
        )
        packets[label] = check(Path(launch), Path(receipt))
    result = matrix({k: p["summary"] for k, p in packets.items()})
    result["inputs"] = {
        k: {f: p[f] for f in ("receipt_sha256", "launch_sha256", "flow_sha256")}
        for k, p in packets.items()
    }
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    cli.add_argument(
        "--item",
        nargs=3,
        action="append",
        required=True,
        metavar=("ID", "LAUNCH", "SCALED_RECEIPT"),
    )
    cli.add_argument("-o", "--output", type=Path, help="new output file")
    args = cli.parse_args()
    result = compare(args.item)
    raw = json.dumps(result, indent=2, allow_nan=False)
    if args.output:
        with args.output.open("x") as f:
            print(raw, file=f)
    else:
        print(raw)


if __name__ == "__main__":
    try:
        main()
    except (ArithmeticError, ValueError, KeyError, IndexError, TypeError, OSError) as exc:
        raise SystemExit("No conclusion: " + str(exc))
