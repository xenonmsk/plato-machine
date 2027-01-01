"""Check the independent deterministic grid and its selected numerical refinement."""

import argparse
import hashlib
import math
import time
from collections import Counter
from decimal import getcontext
from pathlib import Path

from direct import PLAN, clock, cpu, write
from probe import chart, seed
from review import as_decimal, check_summary, coordinates, history, read
from s2shoot import HERE, MASSES, inspect, require, stage

RUNS = {"probe0": (0, 2, 806), "probe1": (1, 2, 303), "local": (0, 4, 290)}


def check(record, context):
    X, Y, M, classify = context
    require(
        record["format"] == "trisolaris.offsets.v1"
        and record["plan_sha"] == hashlib.sha256(PLAN.read_bytes()).hexdigest(),
        "different model",
    )
    assess = clock(read(PLAN))
    require(set(RUNS) == set(record["series"]), "series")
    for name, (start, stride, count) in RUNS.items():
        rows = record["series"][name]
        require(len(rows) == count, "missing attempts")
        for i, r in enumerate(rows):
            j = start + i * stride
            require(
                r["index"] == j and math.isfinite(r["cpu_s"]) and r["cpu_s"] > 0, "run identity"
            )
            # The two operations in the matrix product use binary64.
            # Allow different rounding by NumPy at the last bit.
            require(
                all(
                    abs(float(v) - float(w)) <= 2e-14 * max(1, abs(float(w)))
                    for v, w in zip(
                        r["seed"], seed(j, X, Y, M, local=name == "local"), strict=True
                    )
                ),
                "wrong launch",
            )
            if "reason" in r:
                require(bool(r["reason"]), "missing stop reason")
                if r["reason"] == "screen":
                    require(r["before"] > 0.3, "bad screen")
                continue
            check_summary(r, assess, as_decimal(r["z"]), 14)
            require(r["before"] <= 0.3, "wrong threshold")
        print(
            name,
            len(rows),
            f"{sum(r['cpu_s'] for r in rows):.3f} CPU s",
            dict(Counter(r.get("reason", "retained") for r in rows)),
        )
    point = record["series"]["probe1"][(223 - 1) // 2]
    case = record["polish"]
    p = case["diag"]
    history(p["history"], as_decimal(point["z"]), ["middle", "wide"], True)
    launch = case["launch"]
    z = coordinates(launch)
    require(
        launch["masses"] == list(MASSES)
        and launch["G"] == 1
        and z == coordinates(p["history"][-1]),
        "incompatible refinement",
    )
    summary = p["summary"]
    check_summary(summary, assess, z, 14)
    winding = classify(*z[:2], p["flight"])
    require(
        summary["n"] == winding["n"] == 7
        and all(
            abs(a - b) < 1e-10
            for a, b in zip(summary["winding"], winding["winding"], strict=True)
        ),
        "different lifted angle",
    )
    require(abs(summary["margin"] - winding["margin"]) < 1e-10, "winding lift margin")
    return point


def polish(point, classify, output):
    output.mkdir()
    t0, wall = cpu(), time.monotonic()
    assessments = clock(read(PLAN))
    trace = []
    z = stage(as_decimal(point["z"]), "middle", 8, "1e-15", trace)
    f = inspect(z, 14, "middle")
    mid = dict(**assessments(z, 14, f), **classify(*z[:2], f))
    write(output / "middle.json", mid)
    require(
        mid["zone"] == "negative" and math.dist(mid["winding"], [9, 3]) < 0.01,
        "different target",
    )
    z = stage(z, "wide", 5, "1e-42", trace)
    root = dict(x=str(z[0]), y=str(z[1]), T=str(z[2]), masses=list(MASSES), G=1)
    write(output / "launch.json", root)
    f = inspect(z, 14, "wide")
    summary = dict(**assessments(z, 14, f), **classify(*z[:2], f))
    write(
        output / "diag.json",
        dict(
            flight=f,
            history=trace,
            summary=summary,
            wall=time.monotonic() - wall,
            cpu=cpu() - t0,
        ),
    )
    print("Fresh numerical correction", summary["zone"], summary["shift"])


if __name__ == "__main__":
    getcontext().prec = 100
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", type=Path)
    parser.add_argument("--extract", type=Path)
    opt = parser.parse_args()
    context = chart()
    stored = read(HERE / "offsets.json.gz")
    candidate = check(stored, context)
    entry = stored["polish"]["diag"]["summary"]
    print(
        "Stored numerical result only", entry["zone"], entry["winding"], float(entry["shift"])
    )
    if opt.extract:
        write(opt.extract, stored["polish"]["launch"])
    if opt.refine:
        polish(candidate, context[-1], opt.refine)
