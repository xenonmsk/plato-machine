"""Compare the two archived examples, optionally re-integrating all twenty flights."""

import argparse
import json
import os
from decimal import Decimal
from math import isqrt
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = "1"

from catalogue import load, unique_object
from certify import CREDIT, certify, compare, digest, validate, validate_root
from geometry import S, ceiling, require
from shooting import RADIUS

EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "validation"


def check(record, raw, witness):
    """Check internal consistency conditional on the stored flow calculations."""
    validate(record)
    require(
        witness["format"] == "trisolaris.local.v1" and witness["method"] == "segments",
        "Unexpected certificate type",
    )
    require(
        witness["input_sha256"] == digest(raw) and record["syzygy"] == witness["syzygy"],
        "Candidate reference mismatch",
    )
    root = witness["centre"]
    validate_root(root, record)
    c = witness["contraction"]
    d, e, f = c["denominator"], c["defect_num"], c["residual_num"]
    require(d == 1 << 277 and 0 <= e < d and f >= 0, "Invalid contraction data")
    r = ceiling(f * S, d - e)
    require(
        witness["box_radius"] == RADIUS and r == witness["posterior_radius"] < RADIUS,
        "Posterior mismatch",
    )
    t = 2 * sum(row[4] + row[5] for row in root["X"])
    width = 4 * len(root["X"]) * r
    period = [t - width, t + width]
    ts = [isqrt(a * a * (-root["E"]) ** 3 // S**3) + i for i, a in enumerate(period)]
    b = witness["bounds"]
    require(b["T"] == period and b["T_star"] == ts and b["denominator"] == S, "Period mismatch")
    require(
        b["clearance_lower"] > 0 and max(b["brake_distance_upper"]) * 10**7 < S,
        "Invalid clearance or brake bound",
    )
    require(compare(b)["separated_by_period"] == 100, "Overlap with archived periods")
    return ts


def main():
    parser = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    parser.add_argument(
        "--integrate", action="store_true", help="Rebuild both local inclusions"
    )
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    if not 1 <= args.workers <= 32:
        parser.error("Use 1 to 32 workers")
    lines = (EXAMPLES / "pair.jsonl").read_bytes().splitlines()
    require(len(lines) == 2, "Expected two candidates")
    periods = []
    for i, raw in enumerate(lines, 1):
        witness = load(EXAMPLES / f"row-{i}.json")
        record = json.loads(raw, object_pairs_hook=unique_object, parse_float=Decimal)
        require(
            record["sign"] == 3 - 2 * i and record["m"] == 5 and record["ell"] == 2,
            "Unexpected phase",
        )
        periods.append(check(record, raw, witness))
        if args.integrate:
            certify(record, digest(raw), "segments", args.workers, witness)
    gap = periods[1][0] - periods[0][1]
    require(gap > 0, "The periods overlap")
    print(
        json.dumps(
            dict(
                mode="fresh_integration" if args.integrate else "assuming_stored_enclosures",
                separated_from_catalogue=True,
                T_star_gap_lower_num=gap,
                denominator=S,
                gap_approx=gap / S,
            )
        )
    )


if __name__ == "__main__":
    try:
        main()
    except (
        ArithmeticError,
        RuntimeError,
        OSError,
        KeyError,
        IndexError,
        TypeError,
        ValueError,
    ) as exc:
        raise SystemExit(f"Comparison failed: {exc}") from exc
