"""Check the rational consequences of an Arb Euler half-twist flight."""

import sys
from fractions import Fraction as Q
from math import ceil, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "verification/arb_mass"))
from rational import Interval as I  # noqa: E402
from rational import (  # noqa: E402
    kinetic,
    multiply,
    nonresonance,
    norm,
    quadratic,
    require,
    transpose,
)


def dyadic(line):
    p, e, r, f = (int(v, 16) for v in line.split())
    require(
        0 <= r < 2**32 and max(abs(e), abs(f)) < 4096 and (p or e == 0) and (r or f == 0),
        "bad Arb ball",
    )
    m = p * Q(2) ** e
    h = r * Q(2) ** f
    return I(m - h, m + h)


def inverse(a):
    # Exact inversion of the midpoint of a three by three matrix.
    b = [
        [(x.lo + x.hi) / 2 for x in row] + [Q(i == j) for j in range(3)]
        for i, row in enumerate(a)
    ]
    for k in range(3):
        row = next((i for i in range(k, 3) if b[i][k]), None)
        require(row is not None, "singular midpoint")
        b[k], b[row] = b[row], b[k]
        b[k] = [v / b[k][k] for v in b[k]]
        for i in range(3):
            if i != k:
                b[i] = [x - b[i][k] * y for x, y in zip(b[i], b[k], strict=True)]
    return [[I(x) for x in row[3:]] for row in b]


def multiples(z, limit):
    # C_n(2 cos t)=2 cos(nt), so |C_n'|<=n^2 on [-2,2].
    # Evaluate exactly at one dyadic centre, then inflate once.
    require(-2 <= z.lo <= z.hi <= 2, "index outside [-2,2]")
    q = 2**96
    x = Q(round(q * (z.lo + z.hi) / 2), q)
    err = max(abs(x - z.lo), abs(x - z.hi))
    # Also |C_n'| <= n/sin(t). Bound sin(t) away from zero on the
    # interval enlarged to include x. Round its lower bound down.
    m = ceil(q * max(z.abs_upper(), abs(x)))
    sine = Q(isqrt(4 * q * q - m * m), 2 * q)

    def slope(k):
        return min(k * k, k / sine) if sine else k * k

    c = [Q(2), x]
    for _ in range(2, limit + 1):
        c.append(x * c[-1] - c[-2])
    return [I(v - slope(k) * err, v + slope(k) * err) for k, v in enumerate(c)]


def extended_order(indices, limit=24):
    a, b = [multiples(z, limit) for z in indices]
    for n in range(1, limit + 1):
        if any(a[k].overlaps(b[n - k]) for k in range(n + 1)):
            return n - 1
    return limit


def spectrum(u):
    # Reflection at either Euler section: (r,s,v,w) -> (-s,-r,w,v).
    g, gi = kinetic([I(1)] * 3)
    zero = [[I(0)] * 4 for _ in range(4)]

    def structure(metric, sign):
        return [a + [sign * t for t in b] for a, b in zip(zero, metric, strict=True)] + [
            [-sign * t for t in b] + a for a, b in zip(zero, metric, strict=True)
        ]

    inv = multiply(structure(gi, -1), multiply(transpose(u), structure(g, 1)))
    ident = multiply(inv, u)
    require(
        all(x.contains(int(i == j)) for i, row in enumerate(ident) for j, x in enumerate(row)),
        "symplectic inverse mismatch",
    )
    rev = [
        [(1 if (i < 4) == (j < 4) else -1) * inv[i ^ 2][j ^ 2] for j in range(8)]
        for i in range(8)
    ]
    p = multiply(rev, u)
    tr = sum(p[i][i] for i in range(8))
    e2 = sum(p[i][i] * p[j][j] - p[i][j] * p[j][i] for i in range(8) for j in range(i))
    sigma = tr - 4
    status, delta = quadratic(sigma, e2 - 8 - 4 * sigma)
    roots = [] if delta.lo <= 0 else [(sigma + sign * delta.sqrt()) / 2 for sign in (-1, 1)]
    order = None
    if status == "simple_elliptic":
        order = max(nonresonance(roots), extended_order(roots))
    return dict(
        classification=status,
        indices=[z.endpoints() for z in roots],
        nonresonant_through=order,
    )


def landing(box, t):
    # Scale the outer-to-middle distance to one, align the x-axis and fold
    # into the first quadrant via reflection and exchange of outer bodies.
    a, b = box[:2]
    u, v = box[4] / 3, box[5] / 3
    length = (a.square() + b.square()).sqrt()
    factor = length.sqrt()

    def absolute(z):
        return I(z.abs_lower(), z.abs_upper())

    return [
        absolute((a * u + b * v) / factor),
        absolute((a * v - b * u) / factor),
        t / (length * factor),
    ]


def inspect(raw, row, profile):
    lines = raw.splitlines()
    require(len(lines) == 94 and 0 < int(lines[0]) <= 100000, "invalid output length")
    values = [dyadic(s) for s in lines[1:]]
    x, y, t, r, distance = values[:5]
    require(
        all(v.lo == v.hi for v in [x, y, t, r]) and distance.lo > 0,
        "invalid centre or clearance",
    )
    r = r.lo
    require(r == Q(2) ** (-profile[3]), "radius mismatch")
    original = [Q(row[0]), Q(row[1]), Q(row[2]) / 2]
    center = [x, y, t]
    require(
        all((a - b).abs_upper() < r / 2 for a, b in zip(center, original, strict=True)),
        "input mismatch",
    )
    point, box, rhs = values[5:13], values[13:21], values[21:29]
    u = [values[29 + 8 * i : 37 + 8 * i] for i in range(8)]
    require(
        all(b.lo <= a.lo <= a.hi <= b.hi for a, b in zip(point, box, strict=True)),
        "centre not covered",
    )
    axis = max(range(2), key=lambda i: box[i].abs_lower())
    require(box[axis].abs_lower() > 0, "angular momentum lever unresolved")

    def residual(v):
        return [v[0] + v[2], v[1] + v[3], v[axis + 4] - v[axis + 6]]

    columns = [
        residual([3 * (u[i][4 + j] + u[i][6 + j]) for i in range(8)]) for j in range(2)
    ] + [residual(rhs)]
    df = transpose(columns)
    pre = inverse(df)
    m = multiply(pre, df)
    for i in range(3):
        m[i][i] = m[i][i] - 1
    c = norm(m)
    defect = norm(multiply(pre, [[v] for v in residual(point)]))
    ratio = c + defect / r
    require(ratio < 1, "contraction failed")
    domain = [a + I(-r, r) for a in center]
    vx, vy, tau = domain
    energy = I(Q(5, 2)) - 3 * (vx.square() + vy.square())
    require(min(vx.lo, vy.lo, tau.lo, energy.lo) > 0, "invalid Euler domain")
    invariant = 2 * tau * energy * energy.sqrt()
    return dict(
        steps=int(lines[0]),
        clearance=str(distance.lo),
        axis=axis,
        domain=[z.endpoints() for z in domain],
        landing=[z.endpoints() for z in landing(box, tau)],
        ratio=str(ratio),
        T_star=invariant.endpoints(),
        **spectrum(u),
    )


def matched(a, b):
    return all(
        Q(p) < Q(lo) <= Q(h) < Q(q)
        for (lo, h), (p, q) in zip(a["landing"], b["domain"], strict=True)
    )
