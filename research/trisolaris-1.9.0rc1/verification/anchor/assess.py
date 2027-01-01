"""Generate a physical orbit and test its full Fourier norm against four caps."""

import argparse
import json
import math
from pathlib import Path

from anchor import CAPS, SCALE, Box, Q, bounds, integrate, pair, parse, record, require

# isort: split
import orbit


def input_data(row):
    key = tuple(row["inputs"])
    require(row == orbit.witness("half", key, row["raw"]), "changed shooting receipt")
    t = orbit.inspect(row["raw"], key)
    launch = "".join(
        f"{math.floor(x.lo * SCALE)} {math.ceil(x.hi * SCALE)}\n" for x in t["launch"]
    )
    return key, t, launch


def result(row, spectral, caps):
    key, t, launch = input_data(row)
    require(
        record(key, row["sha256"], launch, spectral["record"]) == spectral,
        "unbound Fourier receipt",
    )
    data = bounds(key, t, parse(key, spectral["record"]))
    require(
        set(caps) == set(CAPS) and all(isinstance(v, Q) and v > 0 for v in caps.values()),
        "positive rational caps",
    )
    inside = all(data[k] < caps[k] for k in caps)
    return dict(
        status="inside" if inside else "unresolved",
        scope="Fourier membership only. Uniqueness of the analytic solution requires a separate contraction.",
        caps={k: str(v) for k, v in caps.items()},
        upper={k: pair(Box(v), 24)[1] for k, v in data.items()},
        launch=orbit.initial(key, t),
        shooting=row,
        spectral=spectral,
    )


def generate(key, caps):
    r = orbit.record(key)
    k, _, text = input_data(r)
    return result(r, integrate(k, r["sha256"], text), caps)


def verify(obj, integrate_again=False):
    row = obj["shooting"]
    caps = {k: Q(v) for k, v in obj["caps"].items()}
    require(result(row, obj["spectral"], caps) == obj, "inconsistent membership record")
    if integrate_again:
        fresh = generate(tuple(row["inputs"]), caps)
        orbit.same(tuple(row["inputs"]), row, fresh["shooting"])
        require(fresh["status"] == obj["status"], "changed membership status")
    return obj["status"]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--solve", type=int, nargs=5, metavar=("A", "B", "C", "P", "N"))
    mode.add_argument("--verify", type=Path)
    cli.add_argument(
        "--integrate", action="store_true", help="also regenerate and identify the local root"
    )
    cli.add_argument("--caps", type=Q, nargs=4, metavar=("ODD", "EVEN", "MEAN", "OSC"))
    args = cli.parse_args()
    if args.solve:
        require(not args.integrate, "--solve always integrates")
        a, b, c, p, n = args.solve
        require(abs(n) <= 10000, "unsupported outer winding")
        data = generate(
            (a, b, c, p, n, 96, 74),
            dict(zip(CAPS, args.caps, strict=True)) if args.caps else CAPS,
        )
        print(json.dumps(data, indent=2))
    else:
        require(not args.caps, "verification uses the saved caps")
        print(
            "Fresh integrations:" if args.integrate else "Stored enclosures assumed:",
            verify(json.loads(args.verify.read_bytes()), args.integrate),
        )
