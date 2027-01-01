"""Validate two trajectories as implicit functions of their common outer mass."""

import subprocess
import sys
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "annulus_check"))
from check import B, S, inverse, need, norm, pi, tangent  # noqa: E402


@lru_cache
def angle(p, n):
    return tangent(p + n, 2 * n)


def output(p, n):
    return -pi() * n * (1 + angle(p, n) * angle(p, n)) / ((p - n) * (p - n))


def tan_box(p, n):
    return B(angle(p.r, n).l, angle(p.l, n).r) if n > 0 else B(angle(p.l, n).l, angle(p.r, n).r)


def query(mode, a, b, p, n, z):
    t = tan_box(p, n) if isinstance(p, B) else angle(p, n)
    return (
        "\n".join([f"{mode} {a} {b} {n}", t.hex_bounds()] + [x.hex_bounds() for x in z]) + "\n"
    )


def solve(q):
    proc = subprocess.run([HERE / "build/clock"], input=q, text=True, capture_output=True)
    need(not proc.returncode and not proc.stderr, proc.stderr[:120])
    return proc.stdout


def parse(s, m):
    def endpoint(v):
        need(1 <= len(v) <= 64, "dyadic")
        q = int(v, 16)
        need(abs(q) < 2**252, "overflow")
        return Q(q, S)

    lines = s.splitlines()
    need(len(lines) == (29 if m else 4), "malformed")
    vals = []
    for line in lines:
        a, b = line.split()
        vals.append(B(endpoint(a), endpoint(b)))
    if not m:
        return vals, None, None, None
    need(vals[24].l > 0, "geometry")
    return (
        vals[:4],
        [vals[k : k + 4] for k in range(4, 24, 5)],
        [vals[k] for k in range(8, 24, 5)],
        vals[25:],
    )


def apply(A, x):
    return [sum((v * w for v, w in zip(row, x, strict=True)), B(0)) for row in A]


def period(a, b, p, n, z, dz, by_q=False):
    v, w, e, h, c = z
    dv, dw, de, dh = dz
    M = a + b
    left = 1 + e * b / M
    right = 1 - e * a / M
    kin = w * w * M * M / (e * e * 2)
    H = M + c
    W = e * (B(a) / left + B(b) / right)
    E = a * b + c * W - v * v * a * b / 2 - kin * c / H
    dkin = M * M * w * (dw - w * de / e) / (e * e)
    dE = (
        c * de * (B(a) / (left * left) + B(b) / (right * right)) - v * dv * a * b - dkin * c / H
    )
    if not by_q:
        dE = dE + W - kin * M / (H * H)
    fac = 2 * (p - n) * (E / M).sqrt()
    return fac * h * E, fac * (dh * E + 3 * h * dE / 2) + (
        2 * h * E * (E / M).sqrt() if by_q else 0
    )


def inverse_bounds(rhs, d):
    # Solve x=rhs+(I-CJ)x. Three componentwise substitutions reduce wrapping.
    factor = norm(d)
    speed = max(t.size() for t in rhs)
    err = factor * speed / (1 - factor)
    dy = [t + B(-err, err) for t in rhs]
    for _ in range(3):
        dy = [(a + b).floor_grid(S) for a, b in zip(rhs, apply(d, dy), strict=True)]
    return dy


def sheet(inputs, n, launch, point, box):
    a, b, p, q, c, radius, span = inputs
    area = [B(y - radius, y + radius) for y in launch] + [B(c - span, c + span)]
    need(area[2].l > 0 and area[2].r < Q(1, 2) and area[4].l > 0, "domain")
    need(area[3].l > 0 and area[0].l > 0 and (area[1] * n).l > 0, "initial directions")
    need(q.l >= 128 and tan_box(q, n).size() < Q(1, 4), "rotation branch")
    names = [
        query("point", a, b, p, n, [B(y) for y in launch + [c]]),
        query("box", a, b, q, n, area),
    ]
    if point is None:
        point, box = map(solve, names)
    f, _, _, _ = parse(point, False)
    _, J, A, L = parse(box, True)
    tan = tan_box(q, n)
    slope = -pi() * n * (1 + tan * tan) / ((q - n) * (q - n))
    P = [slope * x for x in L]
    C = inverse(J)
    R = [
        [B(i == j) - sum((C[i][k] * J[k][j] for k in range(4)), B(0)) for j in range(4)]
        for i in range(4)
    ]
    contraction = norm(R)
    residual = max(t.size() for t in apply(C, f))
    mass = [-t for t in apply(C, A)]
    ratio = [-t for t in apply(C, P)]
    eta = (
        contraction
        + (
            residual
            + max(
                x.size() * span + y.size() * (q.r - p) for x, y in zip(mass, ratio, strict=True)
            )
        )
        / radius
    )
    need(eta < 1, "implicit branch contraction")
    post = residual / (1 - contraction)
    center = [B(u - post, u + post) for u in launch] + [B(c)]
    T, _ = period(a, b, p, n, center, [B(0)] * 4)
    _, dc = period(a, b, q, n, area, inverse_bounds(mass, R))
    _, dp = period(a, b, q, n, area, inverse_bounds(ratio, R), True)
    return T, dc, dp, eta, post, [point, box]


def track(a, b, ints, power, cc, pp, rows=None, debug=False):
    need(len(ints) == 10 and all(type(x) is int and abs(x) < 2**252 for x in ints), "center")
    p, c, *z = [Q(x, S) for x in ints]
    radius, span, width = [Q(1, 2**k) for k in (power, cc, pp)]
    q = B(p - width, p + width)
    inputs = a, b, p, q, c, radius, span
    sol = [
        sheet(inputs, n, z[k * 4 : k * 4 + 4], *(rows[k] if rows is not None else (None, None)))
        for k, n in enumerate((1, -1))
    ]
    (T, Tc, Tp, *_), (U, Uc, Up, *_) = sol
    gap, dc, dp = U - T, Uc - Tc, Up - Tp
    if debug:
        print(
            float(p),
            float(c),
            [float(r[3]) for r in sol],
            "gap",
            float(gap.l),
            float(gap.r),
            "dc",
            float(dc.l),
            float(dc.r),
            "dp",
            float(dp.l),
            float(dp.r),
            flush=True,
        )
    need(dc.l > 0 and dp.r < 0, "unresolved direction")
    root_c = c - gap / dc
    root_p = p + gap / (-dp)
    need(c - span < root_c.l <= root_c.r < c + span, "mass crossing")
    need(q.l < root_p.l <= root_p.r < q.r, "frequency crossing")
    return [r[-1] for r in sol], root_c, root_p, dc, dp, T, Tc, Tp, gap
