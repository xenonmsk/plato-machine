"""Bound the two mass ratios from a point release within a verified shape patch."""

import argparse
import json
from fractions import Fraction as Q

from certify import (
    BASE,
    CREDIT,
    HERE,
    I,
    audit,
    digest,
    inverse,
    multiply,
    norm,
    parse_output,
    read,
    require,
)


def outward(v):
    grid = 1 << 200
    return I(Q(v.lo * grid // 1, grid), Q(-(-v.hi * grid // 1), grid))


def infer(record, target):
    r = record["result"]
    origin = list(map(Q, r["center"][:2]))
    half = Q(1, 1 << r["shape"]["shape_radius_bits"])
    require(
        len(target) == 2
        and max(abs(a - b) for a, b in zip(origin, target, strict=True)) <= half,
        "Shape outside guaranteed square",
    )
    jac = [[I(*e) for e in row] for row in r["shape"]["jacobian"]]
    left = inverse([[I((v.lo + v.hi) / 2) for v in row] for row in jac])
    remainder = multiply(left, jac)
    for i in range(2):
        remainder[i][i] -= 1
    require(norm(remainder) < 1, "Inverse test")
    _, balls = parse_output(record["output"])
    correction = multiply(
        left, [[I(t) - balls[k + "_nominal"]] for t, k in zip(target, ("x", "y"), strict=True)]
    )
    w = Q(r["mass_halfwidth"])
    error = [[I(-w, w)], [I(-w, w)]]
    for _ in range(32):
        delta = multiply(remainder, error)
        for j in range(2):
            z = outward(correction[j][0] - delta[j][0])
            old = error[j][0]
            error[j][0] = I(max(z.lo, old.lo), min(z.hi, old.hi))
    return [
        (Q(m) + e[0]).endpoints() for m, e in zip(record["parameters"][3:], error, strict=True)
    ]


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    p.add_argument("label", choices=("s01", "unequal", "target"))
    p.add_argument("x", type=Q)
    p.add_argument("y", type=Q)
    a = p.parse_args()
    file = a.label + ".json"
    patch = HERE / "examples" / file
    r = audit(BASE / "examples/inputs" / file, BASE / "examples/proofs" / file, read(patch))
    target = [a.x, a.y]
    output = dict(
        shape=list(map(str, target)),
        mass1=1,
        mass_ratios=infer(r, target),
        anchor=a.label,
        patch_sha256=digest(patch),
        scope="Unique on the verified branch only. Stored enclosures assumed.",
        credit=CREDIT,
    )
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, ArithmeticError, OSError) as error:
        raise SystemExit(str(error))
