"""Export labelled inertial states at energy −1 with outward decimal bounds."""

import argparse
import json
from fractions import Fraction

from audit import HERE, Box, audit, calculate, inspect, pair, require, witness


def initial(row):
    key = row["inputs"]
    require(row == witness(row["group"], key, row["raw"]), "inconsistent receipt")
    p, n, _, _ = key
    t = inspect(row["raw"], key)
    err = t["posterior"]
    v, w, e, _ = [Box(z - err, z + err) for z in t["center"]]
    B = t["bind"]
    Y = e.inverse()
    a = Box(2).sqrt() / B.sqrt()
    Xp, Yp = v * a, w * Y * a
    x = [B * (-Y / 3 - Fraction(1, 2)), B * (-Y / 3 + Fraction(1, 2)), B * Y * 2 / 3]
    vy = [-Yp / 3 - Xp / 2, -Yp / 3 + Xp / 2, Yp * 2 / 3]
    require(sum(x).contains(0) and sum(vy).contains(0), "nonzero barycentre")
    potential = sum((x[j] - x[i]).inverse() for i, j in ((0, 1), (0, 2), (1, 2)))
    kinetic = sum(u.square() for u in vy) / 2
    require((kinetic - potential).contains(-1), "wrong energy")
    require(
        (vy[1] - vy[0]).lo > 0 and ((vy[2] - (vy[1] + vy[0]) / 2) * n).lo > 0,
        "reversed velocity",
    )

    def vec(u, v):
        return [pair(u, 32), pair(v, 32)]

    return dict(
        winding_12_13_23=[p, n, n],
        G=1,
        masses=[1, 1, 1],
        energy=-1,
        time=0,
        positions=[vec(u, Box(0)) for u in x],
        velocities=[vec(Box(0), u) for u in vy],
        period=pair(t["period"], 32),
        thickness=pair(t["thickness"], 32),
        source_quarter_sha256=row["sha256"],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--pair",
        type=int,
        nargs=2,
        metavar=("P", "N"),
        help="solve a new pair and include the receipt",
    )
    parser.add_argument("--check", action="store_true", help="check the stored export")
    args = parser.parse_args()
    if args.pair:
        require(not args.check, "choose one mode")
        key = tuple(args.pair) + (80, 112)
        w = witness("custom", key, calculate(key))
        result = dict(orbit=initial(w), receipt=w)
    else:
        rows = json.loads((HERE / "sample/receipts.json").read_bytes())
        audit(rows)
        result = [initial(row) for row in rows if row["group"] == "series"]
        if args.check:
            require(
                result == json.loads((HERE / "sample/launches.json").read_bytes()),
                "launch mismatch",
            )
            print("Checked", len(result), "physical launch enclosures.")
            return
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
