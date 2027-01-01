"""Uniform nonzero angular momentum under an inner winding cap."""

import argparse

from census import Q, fixed, ranks, require
from monotone import RADII, audit


def exclusion(m, u):
    require(0 < m < Q(2, 3) and 0 < u.lo <= u.hi < Q(1, 48), "not interior")
    a, b = fixed.neighbors(u)
    g = min(u.lo - a, b - u.hi)
    z = 16 * Q(6077, 10000) * g
    require(
        g > 0 and (1 - RADII[0]) ** 2 / (4 * Q(1042, 1000)) > Q(12, 25) ** 2, "normalization"
    )
    J = Q(12, 25) * z / (1 + z)
    return fixed.minimum(a, b) - 1, g, J


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--mass", type=Q, default=Q(1, 8))
    args = cli.parse_args()
    audit()
    src = ranks()
    require(args.mass in src, "mass has no matching receipt")
    cap, g, J = exclusion(args.mass, src[args.mass])
    print(
        "Stored interval enclosures assumed. Third mass",
        args.mass,
        "inner winding through",
        cap,
    )
    for k, q in (("slope gap", g), ("absolute angular momentum", J)):
        e = 0
        while q < 1000:
            q *= 10
            e += 1
        print(k, ">", q // 1, "times 10 to the power", -e)
