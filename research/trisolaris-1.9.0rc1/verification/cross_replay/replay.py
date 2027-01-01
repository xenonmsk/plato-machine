"""Reconstruct the two edge flights and differentiate squared physical clocks."""

import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "clock_crossing"
SOURCE = OLD / "receipts.json"
RECORD = HERE / "sample.json"
sys.path.insert(0, str(HERE.parent / "arb_mass"))
from rational import Interval as B  # noqa:E402
from rational import multiply, require  # noqa:E402

AXES = range(4)


def inverse(J):
    mat = [
        [((x.lo + x.hi) / 2) for x in row] + [Q(i == j) for j in AXES]
        for i, row in enumerate(J)
    ]
    for i in AXES:
        k = max(range(i, 4), key=lambda j: abs(mat[j][i]))
        require(mat[k][i] != 0, "singular midpoint")
        mat[i], mat[k] = mat[k], mat[i]
        div = mat[i][i]
        mat[i] = [x / div for x in mat[i]]
        for j in AXES:
            if i != j:
                mat[j] = [x - y * mat[j][i] for x, y in zip(mat[j], mat[i], strict=True)]
    return [r[4:] for r in mat]


def column(M, v):
    return [sum((x * y for x, y in zip(row, v, strict=True)), B(0)) for row in M]


def grid(x):
    scale = 1 << 260
    return B(Q(math.floor(x.lo * scale), scale), Q(math.ceil(x.hi * scale), scale))


def solve(C, R, rhs):
    """Return z with g_z z + rhs=0."""
    w = [-v for v in column(C, rhs)]
    k = max(sum(v.abs_upper() for v in row) for row in R)
    radius = max(v.abs_upper() for v in w) / (1 - k)
    z = [B(-radius, radius)] * 4
    for _ in range(4):
        z = [grid(a + b) for a, b in zip(w, column(R, z), strict=True)]
    return z


def parse(raw, a, b, sign, profile, mode):
    rows = raw.splitlines()
    keys = {"clear", "side", "lift", *(f"f{i}" for i in AXES)}
    if mode:
        if profile is not None:
            keys.add("action")
        keys.update(f"{k}{i}" for k in "hq" for i in AXES)
        keys.update(f"J{i}{j}" for i in AXES for j in AXES)
    header = " ".join(
        map(
            str,
            [
                "edges",
                1,
                a,
                b,
                sign,
                *((76, 23, 4) if mode else (104, 54, 0)),
                *(profile or []),
            ],
        )
    )
    if profile is None:
        header = " ".join(
            map(str, ["wide", 1, a, b, sign, *((48, 15, 4) if mode else (42, 20, 0))])
        )
    require(
        len(rows) == len(keys) + 2 and rows[0] == header and rows[-1] == "success", "truncated"
    )
    data = {}
    for line in rows[1:-1]:
        name, *v = line.split()
        require(
            name in keys and name not in data and len(v) == 4 and all(len(r) <= 96 for r in v),
            "bad field",
        )
        m, e, r, f = [int(x, 16) for x in v]
        require(max(abs(e), abs(f)) <= 2048 and r >= 0, "malformed ball")
        x, y = m * Q(2) ** e, r * Q(2) ** f
        data[name] = B(x - y, x + y)
    require(all(data[k].lo > 0 for k in ("clear", "side", "lift")), "geometry")
    return data


def raw_inputs(a, b, sign, center, profile):
    i = 2 if sign == 1 else 6
    for k in [0, 1]:
        yield (
            " ".join(map(str, [a, b, sign, *profile, k, *center[:2], *center[i : i + 4]]))
            + "\n"
        )


def compute(a, b, sign, center, profile):
    return [
        subprocess.run(
            [HERE / "build/edges"], capture_output=True, check=True, text=True, input=s
        ).stdout
        for s in raw_inputs(a, b, sign, center, profile)
    ]


def clock(a, b, sign, q, c, z, dz, variable):
    v, w, e, h = z
    dv, dw, de, dh = dz
    # Outer unscaled speed and inverse distances in physical coordinates.
    M = a + b
    H = M + c
    R = e.inverse()
    dR = -de / e.square()
    U = w * R
    dU = dw * R + w * dR
    left, right = (R + Q(b, M)).inverse(), (R - Q(a, M)).inverse()
    W = a * left + b * right
    E = a * b + c * W - a * b * v.square() / 2 - c / H * (M * M) * U.square() / 2
    require(E.lo > 0, "binding")
    dE = (
        -c * dR * (a * left.square() + b * right.square())
        - a * b * v * dv
        - c / H * (M * M) * U * dU
    )
    if variable == "c":
        dE = dE + W - M**3 * U.square() / (2 * H.square())
    # G=1, E_phys=-1. Compare squared times per outer turn.
    A = h * (q - sign)
    dA = dh * (q - sign) + (h if variable == "q" else 0)
    return 4 * A.square() * E.square() * E / M, 4 * A * E.square() * (
        2 * dA * E + 3 * A * dE
    ) / M


def physical(a, b, sign, q, c, z, action):
    M = a + b
    H = M + c
    v, w, e, h = z
    # Compare to the three-body energy in the centre-of-mass frame.
    X = -c / H / e
    U = -c / H * w / e
    pos = [X - Q(b, M), X + Q(a, M), M * H.inverse() / e]
    vel = [U - Q(b, M) * v, U + Q(a, M) * v, M * H.inverse() * w / e]
    masses = [B(a), B(b), c]
    potential = sum(
        masses[i] * masses[j] / (pos[j] - pos[i]) for i, j in ((0, 1), (0, 2), (1, 2))
    )
    binding = potential - M * sum(t * u.square() for t, u in zip(masses, vel, strict=True)) / 2
    J = (binding * M).sqrt() * sum(t * x * u for t, x, u in zip(masses, pos, vel, strict=True))
    need = sign * J
    require(need.lo > 0 and binding.lo > 0 and action.lo > 0, "rotation or energy")
    full = 2 * (q - sign) * h * binding * (binding / M).sqrt()
    dc = (q - sign) * (binding / M).sqrt() * action
    dp = (full - sign * PI * J) / (q - sign)
    return 2 * full * dc, 2 * full * dp, J


def atani(d):
    z = [Q((-1) ** k, (1 + 2 * k) * d ** (1 + 2 * k)) for k in range(63)]
    return B(sum(z[:-1]), sum(z))


PI = 16 * atani(5) - 4 * atani(239)


def branch(a, b, sign, z0, q, c, profile, raw, verbose=False, point_profile=None):
    point, box = [
        parse(v, a, b, sign, profile if j or point_profile is None else point_profile, j)
        for j, v in enumerate(raw)
    ]
    J = [[box[f"J{i}{j}"] for j in range(3)] + [box[f"h{i}"]] for i in AXES]
    C = inverse(J)
    R = [[B(i == j) - x for j, x in enumerate(row)] for i, row in enumerate(multiply(C, J))]
    K = max(sum(x.abs_upper() for x in row) for row in R)
    require(K < 1, "singular Jacobian")
    err = max(x.abs_upper() for x in column(C, [point[f"f{i}"] for i in AXES]))
    post = err / (1 - K)
    radius, dc, dq = [Q(2) ** -t for t in profile]
    cc, qq = B(c - dc, c + dc), B(q - dq, q + dq)
    z = [B(x - radius, x + radius) for x in z0]
    require(
        z[0].lo > 0
        and (z[1] * sign).lo > 0
        and 0 < z[2].lo <= z[2].hi < Q(1, 2)
        and z[3].lo > 0
        and cc.lo > 0
        and qq.lo > 100,
        "domain",
    )
    P = [box[f"q{i}"] for i in AXES]
    A = [box[f"J{i}3"] for i in AXES]
    eta = (
        K
        + (
            err
            + max(
                dc * x.abs_upper() + dq * y.abs_upper()
                for x, y in zip(column(C, A), column(C, P), strict=True)
            )
        )
        / radius
    )
    if verbose:
        print("profile", profile, "K,eta,error", float(K), float(eta), float(post), flush=True)
    require(eta < 1, "inclusion")
    correction = [B(-post, post)] * 4
    shift = column(C, [point[f"f{i}"] for i in AXES])
    for _ in range(2):
        correction = [grid(x - y) for x, y in zip(column(R, correction), shift, strict=True)]
    root = [x + t for x, t in zip(correction, z0, strict=True)]
    T0 = clock(a, b, sign, B(q), B(c), root, [B(0)] * 4, "")[0]
    dcC = clock(a, b, sign, qq, cc, z, solve(C, R, A), "c")[1]
    dqC = clock(a, b, sign, qq, cc, z, solve(C, R, P), "q")[1]
    altc, altq, J0 = physical(a, b, sign, qq, cc, z, box["action"])
    require(dcC.overlaps(altc) and dqC.overlaps(altq), "action mismatch")
    return [grid(t) for t in (T0, dcC, dqC, altc, altq, J0)], eta, post


def boxpair(row, profile, raw, verbose=False):
    q, c, *z = [Q(x, 2**202) for x in row["center"]]
    a, b = row["a"], row["b"]
    side = [
        branch(a, b, s, z[4 * k : 4 * k + 4], q, c, profile, raw[k], verbose)
        for k, s in enumerate([1, -1])
    ]
    gap, dc, dq, c2, q2, jdiff = [u - t for t, u in zip(side[0][0], side[1][0], strict=True)]
    if verbose:
        for k, x in zip(["gap", "dc", "dq"], (gap, dc, dq)):
            print(k, float(x.lo), float(x.hi))
    if verbose:
        print("independent", float(c2.lo), float(c2.hi), float(q2.lo), float(q2.hi))
    require(c2.lo > 0 and q2.hi < 0, "unresolved action")
    require(dc.lo > 0 and dq.hi < 0, "unresolved signs")
    rho = B(q) - gap / dq
    m = B(c) - gap / dc
    if verbose:
        print("mass,ratio offset", float((m - c).abs_upper()), float((rho - q).abs_upper()))
    return side, gap, dc, dq, m, rho
