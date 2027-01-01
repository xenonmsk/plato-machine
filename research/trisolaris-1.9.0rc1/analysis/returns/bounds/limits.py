"""Test two classes of sufficient error estimates at the two S2 clocks."""

from __future__ import annotations

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

from assess import CREDIT, HERE, PLAN_SHA, SCALE, evaluate, require
from envelope import absolute, compare

EXAMPLES = HERE.parent / "examples"
CASES = (
    ("14-positive-0", 14, "positive"),
    ("14-negative-6", 14, "negative"),
    ("22-control", 22, "negative"),
    ("22-counter", 22, "negative"),
)


def ranges(row):
    """Rational intervals reconstructed entirely from outward display integers."""
    require(
        row["scale"] == SCALE
        and row["clock_verified_from_stored_events"] is True
        and row["plan_sha256"] == PLAN_SHA
        and row["energy"] == -1,
        "unverified case",
    )
    radii = list(map(absolute, row["launch_linear_modes"]))
    lo, hi = (Q(max(s), SCALE) for s in zip(*radii, strict=True))
    require(lo > 0 and row["q"] > 0, "no resolved radius")
    q = row["q"]
    e = Q(absolute(row["launch_quartic"]["signed_error"])[0], SCALE)
    u = Q(absolute(row["launch_quartic"]["model"])[1], SCALE)
    return dict(
        radius=(lo, hi),
        slow_time=(q * lo**2, q * hi**2),
        error_ratio_min=e / hi,
        threshold_max=u / lo,
        cubic_clock_error_min=e / (q**3 * hi**5),
        cubic_clock_threshold_max=u / (q**3 * lo**5),
    )


def obstruction(a, b):
    # Both signs already agree with the leading model. This obstruction
    # concerns the absolute remainder test, not sign agreement itself.
    require(
        a["window"] == b["window"] == "negative" and a["shift_sign"] == b["shift_sign"] == -1,
        "unexpected sign or window",
    )
    require(
        a["launch_quartic"]["model"][1] < 0 and b["launch_quartic"]["model"][1] < 0,
        "wrong model sign",
    )
    require(a["q"] < b["q"] and a["mass_box"] == b["mass_box"], "different comparison")
    x, y = ranges(a), ranges(b)
    require(
        y["radius"][1] < x["radius"][0] and y["slow_time"][1] < x["slow_time"][0],
        "undecided order",
    )
    require(y["error_ratio_min"] > x["threshold_max"], "no monotonic obstruction")
    require(y["cubic_clock_error_min"] > x["cubic_clock_threshold_max"], "no power obstruction")
    return dict(
        larger_radius=x, smaller_radius=y, monotone_obstruction=True, power_obstruction=True
    )


def results():
    rows = []
    for label, q, target in CASES:
        root = EXAMPLES / label
        row = evaluate(root / "launch.json", root / "proof.json", q, target)
        rows.append(row)
    positive, negative, control, counter = rows
    require(
        positive["window"] == "positive"
        and positive["shift_sign"] == 1
        and negative["window"] == "negative"
        and negative["shift_sign"] == -1,
        "opposite signs not established",
    )
    require(
        counter["window"] == "positive"
        and counter["shift_sign"] == -1
        and counter["launch_quartic"]["model"][0] > 0,
        "missing sign reversal",
    )
    return dict(
        credit=CREDIT,
        scope="Finite observations conditional on stored interval flights. No winding identification.",
        observations={k: r for (k, _, _), r in zip(CASES, rows, strict=True)},
        calibration=compare(rows[:2]),
        test=compare(rows[2:]),
        obstruction=obstruction(negative, control),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    p.add_argument("-o", "--output", type=Path)
    args = p.parse_args()
    report = results()
    if args.output:
        with args.output.open("x") as f:
            print(json.dumps(report, indent=2, default=str), file=f)
    for name, r in report["observations"].items():
        print(
            name,
            r["window"],
            "shift",
            r["shift"],
            "quartic",
            r["launch_quartic"]["model"],
            "scale",
            r["scale"],
        )
    print("Sufficient integer constants at q=14", report["calibration"]["sufficient_integers"])
    print("q=22 rejects a common fifth-order sign bound.")
    print("Both obstructions on the negative cone verified. Stored enclosures assumed.")


if __name__ == "__main__":
    main()
