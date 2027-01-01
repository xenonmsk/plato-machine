"""Rebuild all physical observables, dropping the verified duplicate only."""

import argparse
import csv
import json
from pathlib import Path

from score import DATA as HOLDOUT
from score import experiment
from verify import (
    CASES,
    HERE,
    LIB,
    compare,
    digest,
    events,
    proof,
    read,
    require,
    summarize,
    validate_word,
)


def reconstruct():
    held = experiment()
    require(held == read(HOLDOUT / "score.json"), "incorrect holdout scores")
    rows = {}
    for label in ("parent", *CASES, "axis", "two-mode"):
        is_new = label in ("axis", "two-mode")
        d = (HOLDOUT if is_new else HERE / "examples") / label
        launch = (
            d / "launch.json" if label != "parent" else LIB / "arb_mass/examples/inputs/S2.json"
        )
        p = proof.inspect(launch, read(d / "proof.json"))
        ev = events.check(p["event_log"], p, parent=label == "parent")
        q = 12 if is_new else CASES[label][0] if label in CASES else 1
        validate_word(ev, q)
        geo = summarize(p, p["approach_log"])
        info = dict(
            energy=geo["energy"],
            angular_momentum=geo["angular_momentum"],
            mass_center=geo["mass_center"],
            mass_radius_bits=geo["mass_radius_bits"],
            period=geo["period"],
            minimum=geo["minimum"],
            q=q,
            chi=ev["chi"],
            count=len(ev["word"]),
            raw=ev["word"],
            spectral=p["arithmetic"]["spectrum"]["classification"],
            receipt=str((d / "proof.json").relative_to(HERE)),
            sha256=digest(d / "proof.json"),
        )
        rows[label] = info
    pairs = compare.matrix(rows)
    require(len(rows) == 10 and len(pairs["comparisons"]) == 45, "wrong inventory")
    require(all(c["distinct_by_period"] for c in pairs["comparisons"]), "overlapping periods")
    for a, b in (
        ("axis", "two-mode"),
        ("14-negative-6", "14-positive-0"),
        ("26-negative-5", "26-positive-307"),
    ):
        require(rows[a]["raw"] == rows[b]["raw"], "word mismatch")
        lo, hi = compare.line(rows[a])["period"], compare.line(rows[b])["period"]
        mid = compare.line(rows["parent"])["period"] * (rows[a]["q"] // 2)
        require(lo.hi < mid.lo <= mid.hi < hi.lo, "mean clock not straddled")
    return rows, pairs


def main():
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("-o", type=Path, help="new output directory")
    args = cmd.parse_args()
    rows, pairs = reconstruct()
    value = dict(rows=rows, pairs=pairs)
    if (HERE / "inventory.json").exists():
        require(value == read(HERE / "inventory.json"), "inventory mismatch")
    if args.o:
        args.o.mkdir()
        (args.o / "inventory.json").write_text(json.dumps(value, indent=2) + "\n")
        with (args.o / "inventory.csv").open("x", newline="") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(
                [
                    "record",
                    "q",
                    "chi",
                    "period_low",
                    "period_high",
                    "events",
                    "spectrum",
                    "word",
                    "receipt",
                ]
            )
            for key, r in rows.items():
                out.writerow(
                    [
                        key,
                        r["q"],
                        r["chi"],
                        *r["period"],
                        r["count"],
                        r["spectral"],
                        r["raw"],
                        r["receipt"],
                    ]
                )
    print(
        "Ten separated periods including S2. The ordinary and axis launches at q=12 are counted once."
    )
    print("Stored bounds assumed. No search or integration.")


if __name__ == "__main__":
    main()
