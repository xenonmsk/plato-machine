"""Exploratory fixed-point Newton solver, separate from interval validation."""

from fractions import Fraction as Q
from math import pi

from bridge import B, S, apply, inverse, need, output, parse, period, query, solve


def mid(x):
    return Q(round((x.l + x.r) * S / 2), S)


def trajectory(a, b, p, n, c, by_q=False):
    M = a + b
    z = [Q(x) for x in (1.0, n / p, (M / (M + float(c)) / p**2) ** (1 / 3), pi * p / (p - n))]
    for mode in ["rough"] * 5 + ["slope", "refine", "refine"]:
        launch = [B(x) for x in z + [c]]
        f, J, A, D = parse(solve(query(mode, a, b, p, n, launch)), mode != "refine")
        if J:
            if by_q:
                A = [output(p, n) * v for v in D]
            C = inverse(J)
            dz = [-x for x in apply(C, A)]
        delta = apply(C, f)
        z = [x - mid(t) for x, t in zip(z, delta, strict=True)]
    need(max(x.size() for x in delta) < Q(1, 10**44), "stalled")
    launch = [B(x) for x in z + [c]]
    T, Tc = period(a, b, p, n, launch, dz, by_q)
    return z, mid(T), mid(Tc)


def discover(a, b, p, by_q=False):
    M = a + b
    c = Q(round(S * (p * abs((a - b) / M) ** 3 * (225 / 1552) ** 1.5 * M - M)), S)
    if by_q:
        c = Q(6 - a - b)
        p = Q(round(S * (1552 / 225) ** 1.5 * 6 / M / abs((a - b) / M) ** 3), S)
    for _ in range(7):
        pos, t, dt = trajectory(a, b, p, 1, c, by_q)
        neg, u, du = trajectory(a, b, p, -1, c, by_q)
        step = Q(round(S * (u - t) / (du - dt)), S)
        print(a, b, float(p), float(c), float(u - t), float(du - dt), float(step), flush=True)
        if abs(step) < Q(1, 10**31):
            return [int(x * S) for x in [p, c] + pos + neg]
        if by_q:
            p -= step
        else:
            c -= step
    raise ArithmeticError("clock solver stalled")


if __name__ == "__main__":
    import json
    import sys

    a, b, p = map(int, sys.argv[1:4])
    h = discover(a, b, p, by_q=len(sys.argv) > 5)
    with open(sys.argv[4], "x") as f:
        print(json.dumps(h), file=f)
