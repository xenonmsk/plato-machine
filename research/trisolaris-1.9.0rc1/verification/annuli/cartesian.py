"""Numerical check in twelve physical variables with a separate GMP solver."""

import argparse
import json
import sys
from decimal import Decimal as D
from decimal import localcontext
from pathlib import Path

from audit import HERE, inspect, parse, require

sys.path.insert(0, str(HERE.parent))
from precision_check import integrate  # noqa: E402


def num(r):
    return D(r.numerator) / D(r.denominator)


def middle(x):
    return num((x.lo + x.hi) / 2)


def launch(record):
    inp = record["inputs"]
    s = inspect(record["raw"], inp)
    v, w, e, h = map(num, s["center"])
    radius = 1 / e
    # Recover the physical initial backing energy without the interval table.
    x, vx = D(1), D(2).sqrt() * v
    y, vy = radius, D(2).sqrt() * w / e
    B = 1 + 1 / (y - x / 2) + 1 / (y + x / 2) - vx**2 / 4 - vy**2 / 3
    q = [-y / 3 - x / 2, 0, -y / 3 + x / 2, 0, 2 * y / 3, 0]
    velocity = [0, -vy / 3 - vx / 2, 0, -vy / 3 + vx / 2, 0, 2 * vy / 3]
    state = [a * B for a in q] + [a / B.sqrt() for a in velocity]
    quarter = h * B * B.sqrt() / D(2).sqrt()
    return state, quarter


def distance(a, b):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2).sqrt()


def potential(z):
    q = [z[2 * i : 2 * i + 2] for i in range(3)]
    return sum(1 / distance(q[i], q[j]) for i, j in ((0, 1), (1, 2), (2, 0)))


def review(row, period):
    inputs = row["inputs"]
    p, n = inputs[:2]
    data = parse(row["raw"], inputs)
    state, dt = launch(row)
    k = inspect(row["raw"], inputs)["thickness"]
    samples, diag = integrate(state, dt, DIGITS, 0.103, 90000, parts=16)
    end = samples[-1]
    sn, cs = middle(data["sin"]), middle(data["cos"])

    def separate(block):
        a, b, c, d, f, g = block
        return c - a, d - b, f - (a + c) / 2, g - (b + d) / 2

    a, b, c, d = separate(end[:6])
    u, v, w, t = separate(end[6:])
    residual = max(
        abs(a * cs + b * sn), abs(c * sn - d * cs), abs(v * cs - u * sn), abs(w * cs + t * sn)
    )
    observed = max(abs(2 / potential(z) - 1) for z in [state] + samples)
    require(residual < D("1e-24"), "Cartesian quarter mismatch")
    require(abs(observed - middle(k)) < D("1e-24"), "endpoint thickness mismatch")
    result = dict(
        p=p,
        n=n,
        quarter_residual=str(residual),
        sampled_thickness=str(observed),
        energy_drift=str(diag["energy_error"]),
    )
    if period:
        full, _ = integrate(state, dt * 4 * (p - n), DIGITS, 0.103, 100000, parts=1)
        gap = max(abs(x - y) for x, y in zip(full[0], state, strict=True))
        require(gap < D("1e-21"), "full return failed")
        result["full_residual"] = str(gap)
    return result


DIGITS = 57
if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--full",
        action="store_true",
        help="also integrate full periods of the two shortest pairs",
    )
    cli.add_argument("-o", type=Path)
    args = cli.parse_args()
    with localcontext() as ctx:
        ctx.prec = 120
        rows = [
            review(row, args.full and row["inputs"][0] <= 32)
            for row in json.loads((HERE / "sample/receipts.json").read_bytes())
            if row["group"] == "series"
        ]
    if args.o:
        with args.o.open("x") as f:
            print(json.dumps(rows, indent=2), file=f)
    print(
        "Numerical Cartesian checks:",
        len(rows),
        "quarters,",
        sum("full_residual" in r for r in rows),
        "full periods.",
    )
    print("Maximum quarter residual", max(D(r["quarter_residual"]) for r in rows))
