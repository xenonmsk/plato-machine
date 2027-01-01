"""Test a proposed fifth-order remainder envelope on finitely many certified roots.

This is an observational stress test. It does not bound a normal-form remainder
on unobserved points, other cycles or a full launch window.
"""

from __future__ import annotations

import argparse
import json
import math
from fractions import Fraction as Q
from pathlib import Path

from assess import CREDIT, PLAN_SHA, SCALE, evaluate, require


def absolute(pair):
    a, b = pair
    require(a <= b, "reversed bounds")
    return max(0, a, -b), max(abs(a), abs(b))


def coefficient(model, rad):
    ml, mh = absolute(model["model"])
    el, eh = absolute(model["signed_error"])
    small, large = rad
    require(0 < small <= large, "origin unresolved")
    return (
        Q(el * SCALE**4, large**5),
        Q(eh * SCALE**4, small**5),
        Q(ml * SCALE**4, large**5),
        Q(mh * SCALE**4, small**5),
    )


def compare(rows):
    """Take already checked assessment records and obtain finite constraints."""
    require(len(rows) > 0, "no observations")
    records = []
    bounds = []
    for r in rows:
        require(
            r["plan_sha256"] == PLAN_SHA
            and r["scale"] == SCALE
            and r["energy"] == -1
            and r["clock_verified_from_stored_events"] is True,
            "incompatible clock",
        )
        sizes = [absolute(pair) for pair in r["launch_linear_modes"]]
        rad = [max(a) for a in zip(*sizes, strict=True)]
        c = coefficient(r["launch_quartic"], rad)
        bounds.append(c)
        records.append(
            dict(
                source_sha256=r["source_sha256"],
                q=r["q"],
                window=r["window"],
                sign=r["shift_sign"],
                ratio_floor=math.floor(c[0]),
                ratio_ceiling=math.ceil(c[1]),
                threshold_floor=math.floor(c[2]),
                threshold_ceiling=math.ceil(c[3]),
            )
        )
    low = max(v[0] for v in bounds)
    high = max(v[1] for v in bounds)
    small = min(v[2] for v in bounds)
    big = min(v[3] for v in bounds)
    status = (
        "common_bound_for_sample"
        if high < small
        else "common_bound_impossible"
        if low >= big
        else "unresolved"
    )
    first = math.ceil(high)
    last = math.ceil(small) - 1
    return dict(
        format="trisolaris.sample-remainder.v1",
        credit=CREDIT,
        plan_sha256=PLAN_SHA,
        scope="Stored flows and certified marks assumed. Only the supplied points, with the maximum norm of the two linear modes.",
        observations=records,
        outcome=status,
        covering_coefficient=[str(low), str(high)],
        loss_of_sign=[str(small), str(big)],
        sufficient_integers=[first, last] if first <= last else None,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    p.add_argument(
        "--case",
        nargs=4,
        metavar=("LAUNCH", "RECEIPT", "Q", "TARGET"),
        action="append",
        required=True,
    )
    p.add_argument("-o", "--output", type=Path)
    args = p.parse_args()
    rows = [evaluate(src, receipt, int(q), label) for src, receipt, q, label in args.case]
    report = compare(rows)
    text = json.dumps(report, indent=2)
    if args.output:
        with args.output.open("x") as f:
            print(text, file=f)
    else:
        print(text)


if __name__ == "__main__":
    main()
