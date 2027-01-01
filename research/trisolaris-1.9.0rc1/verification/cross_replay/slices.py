"""Extend the three fixed-mass sign checks to their original ratio windows."""

import argparse
import json
import subprocess

from replay import branch, raw_inputs
from study import (
    HERE,
    OLD,
    OUTPUT,
    PIN,
    PROFILE,
    RECORD,
    REFERENCE_SHA,
    SOURCE,
    SOURCE_SHA,
    B,
    Q,
    exact,
    require,
    study,
)


def run(fresh):
    data = exact(RECORD, PIN)
    proof, _ = study(data)
    require(proof == json.loads(OUTPUT.read_bytes()), "local proof")
    primary = exact(SOURCE, SOURCE_SHA)
    expected = exact(OLD / "results.json", REFERENCE_SHA)
    saved = exact(
        HERE / "slices.json", "352acc242fbf8038da812daab9f24a3f7b3085c6e23cfcbd887c0415a6b7a95c"
    )
    for i, g in enumerate(primary):
        row = g["local"][1]
        P, _, D = row["profile"]
        profile = P, 99, D
        a, b = row["a"], row["b"]
        q, c, *z = [Q(v, 1 << 202) for v in row["center"]]
        sides = []
        for k, s in enumerate((1, -1)):
            point = data["local"][3 * i + 1][k][0]
            box = saved[2 * i + k]
            if fresh:
                arg = list(raw_inputs(a, b, s, row["center"], profile))[1]
                box = subprocess.run(
                    [HERE / "build/edges"],
                    input=arg,
                    check=True,
                    capture_output=True,
                    text=True,
                ).stdout
                require(saved[2 * i + k] == box, "fresh derivative differs")
            side = branch(
                a,
                b,
                s,
                z[4 * k : 4 * k + 4],
                q,
                c,
                profile,
                [point, box],
                point_profile=PROFILE,
            )
            sides.append(side[0])
        slope = sides[1][4] - sides[0][4]
        require(slope.hi < 0, "ratio derivative via physical angular momentum")
        bracket = B(*proof[i]["crossings"][1]["other_parameter"])
        for k, r in enumerate(expected["studies"][i]["local"][1]["rational_examples"]):
            x = Q(r["inner"], r["outer"])
            require(
                abs(x - q) < Q(2) ** -D and (x < bracket.lo if k == 0 else x > bracket.hi),
                "sidedness",
            )
            print(a, b, x, "longer retrograde" if k == 0 else "shorter retrograde")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--integrate",
        action="store_true",
        help="repeat six enlarged derivative flights using the stored centre residuals",
    )
    run(p.parse_args().integrate)
