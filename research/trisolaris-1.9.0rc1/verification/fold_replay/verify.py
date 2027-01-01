"""Check the Euler fold in Jacobi coordinates with a directed fixed-point worker."""

import argparse
import hashlib
import json
import math
import subprocess
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "zero_periodic"
DIGEST = "611ddd9d869f4da07f649ee5f39dd22cd0c1da36f26132d50434776fd91838d2"
S = 2**288
F = (2, 3, 5)
MODES = {"center": (0, 48), "linear": (8, 35), "graph": (3, 22)}


def need(c, s):
    if not c:
        raise ValueError(s)


class I:  # noqa: E742
    __slots__ = ("lo", "hi")

    def __init__(self, a, b=None):
        self.lo = Q(a)
        self.hi = Q(a if b is None else b)
        need(self.lo <= self.hi, "reversed endpoints")

    def __add__(self, t):
        if isinstance(t, I):
            return I(self.lo + t.lo, self.hi + t.hi)
        return I(self.lo + t, self.hi + t)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, t):
        return self + (-t)

    def __rsub__(self, t):
        return t + (-self)

    def __mul__(self, t):
        if isinstance(t, I):
            v = (self.lo * t.lo, self.hi * t.lo, self.lo * t.hi, self.hi * t.hi)
        else:
            v = (self.lo * t, self.hi * t)
        return I(min(v), max(v))

    __rmul__ = __mul__

    def __truediv__(self, t):
        if isinstance(t, I):
            return self * t.inv()
        return self * (1 / Q(t))

    def __rtruediv__(self, t):
        return self.inv() * t

    def mag(self):
        return max(-self.lo, self.hi)

    def mid(self):
        return (self.lo + self.hi) / 2

    def inv(self):
        need(self.lo * self.hi > 0, "division by zero")
        return I(1 / self.hi, 1 / self.lo)

    def sqrt(self):
        need(self.lo >= 0, "negative square root")
        scale = 2**352
        return I(
            Q(math.isqrt((self.lo * scale**2) // 1), scale),
            Q(math.isqrt((self.hi * scale**2) // 1) + 1, scale),
        )

    def overlaps(self, v):
        return v.lo <= self.hi and self.lo <= v.hi

    def __repr__(self):
        return f"[{float(self.lo)}, {float(self.hi)}]"


def decimals(v, d=30):
    def fmt(n):
        a, b = divmod(abs(n), 10**d)
        return ("-" if n < 0 else "") + str(a) + "." + str(b).zfill(d)

    return [fmt(math.floor(v.lo * 10**d)), fmt(math.ceil(v.hi * 10**d))]


def read_launches():
    rows = json.loads((SOURCE / "receipts.json").read_bytes())
    args = [row["arguments"] for row in rows]
    digest = hashlib.sha256(json.dumps(args, separators=(",", ":")).encode()).hexdigest()
    need(digest == DIGEST, "different launch table")
    return {
        i: tuple(Q(args[i][j]) for j in ((0, 1, 2, 3) if i == 0 else (1, 2, 0, 3)))
        for i in (0, 2, 3, 4, 5, 6, 7)
    }


def profiles():
    yield "c0", 0, "center", 208, 0, 0
    yield "gc", 0, "graph", 280, 0, 0
    yield "g0", 0, "graph", 126, Q(2) ** -45, Q(2) ** -45
    yield "ls", 0, "linear", 134, Q(2) ** -45, Q(2) ** -45
    for i in range(2, 8):
        near = i >= 6
        yield f"c{i}", i, "center", 496 if near else 168, 0, 0
        size = Q(2) ** (-162 if near else -70)
        dm = 0 if near else Q(2) ** -82
        yield f"l{i}", i, "linear", 202 if near else 134, size, dm
        if not near:
            yield f"g{i}", i, "graph", 128, size, dm


def encode(z, r, m):
    parts = []
    for j, u in enumerate(z):
        a = m if j == 2 else r
        parts.append("%x %x" % (math.floor((u - a) * S), math.ceil((u + a) * S)))
    return parts


def run(z, profile):
    _, _, mode, n, r, m = profile
    return subprocess.run(
        [HERE / "build/replay", mode, str(n)],
        input="\n".join(encode(z, r, m)) + "\n",
        text=True,
        capture_output=True,
        check=True,
    ).stdout


def parse(raw, profile, z):
    header, *rows, stop = raw.splitlines()
    _, _, mode, n, r, dm = profile
    D, N = MODES[mode]
    need(header == f"jacobi 1 288 {N} {n} {D} 3123" and stop == "pass", "flight profile")
    need(
        rows[:4] == [f"in{k} {a}" for k, a in enumerate(encode(z, r, dm))], "incompatible input"
    )
    keys = set("speed transverse projection distance2".split())
    keys.update(f"in{j}" for j in range(4))
    for entry, width in (("z", 10 if D == 3 else D + 1), ("a", D + 1)):
        keys.update(f"{entry}{i}{j}" for i in range(8) for j in range(width))
    if D == 3:
        keys.update(f"b{i}" for i in range(8))
        keys.update(f"I{i}" for i in range(5))
    x = {}
    for line in rows:
        k, a, b = line.split()
        need(k in keys and max(len(a), len(b)) <= 80, "unexpected row")
        keys.remove(k)
        u, v = int(a, 16), int(b, 16)
        need(-(1 << 316) < u <= v < (1 << 316), "range")
        x[k] = I(Q(u, S), Q(v, S))
    need(not keys, "incomplete witness")
    for k in "speed transverse projection distance2".split():
        need(x[k].lo > 0, "geometry")
    need(x["z10"].hi < 0 and x["z00"].hi < 0, "bad endpoint orientation")
    return x


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def apply(A, b):
    return [dot(a, b) for a in A]


def matmul(A, B):
    return [[dot(a, b) for b in zip(*B, strict=True)] for a in A]


def precondition(A):
    B = [[v.mid() for v in row] + [Q(j == k) for k in range(3)] for j, row in enumerate(A)]
    for i in range(3):
        j = max(range(i, 3), key=lambda j: abs(B[j][i]))
        B[j], B[i] = B[i], B[j]
        need(B[i][i] != 0, "zero pivot")
        B[i] = [v / B[i][i] for v in B[i]]
        for j in range(3):
            if j != i:
                B[j] = [v - B[j][i] * w for v, w in zip(B[j], B[i], strict=True)]
    C = [row[3:] for row in B]
    q = max(
        sum((x - int(i == j)).mag() for j, x in enumerate(row))
        for i, row in enumerate(matmul(C, A))
    )
    need(q < 1, "singular shooting system")
    return C, q


def solve(A, b):
    C, q = precondition(A)
    c = apply(C, [v.mid() for v in b])
    defect = [x - y for x, y in zip(b, apply(A, c), strict=True)]
    e = max(x.mag() for x in apply(C, defect)) / (1 - q)
    return [I(x - e, x + e) for x in c]


def residual(data):
    return [data[f"z{i}0"] for i in F]


def diff(data):
    return [[data[f"z{i}{k}"] for k in (1, 2, 3)] + [data[f"a{i}0"]] for i in F]


def hess(data):
    def entry(o, i, j):
        i, j = sorted((i, j))
        if j == 3:
            return data[f"b{o}" if i == 3 else f"a{o}{i + 1}"]
        return data[f"z{o}{4 + i + j * (j + 1) // 2}"]

    return [[[entry(k, i, j) for i in range(4)] for j in range(4)] for k in F]


def tangent(J):
    return [I(1)] + solve([row[1:] for row in J], [-row[0] for row in J])


def energy(x, y, m):
    return Q(1, 2) + 2 * m - 9 * m * (x * x + y * y) / (2 + m)


def inside(v, r):
    return I(v - r, v + r)


def graph(z, data):
    wide = data["g0"]
    J = diff(wide)
    H = hess(wide)
    R = Q(2) ** -45
    core = diff(data["gc"])
    for i in range(3):
        for j in range(4):
            t = core[i][j] + I(-R, R) * sum(v.mag() for v in H[i][j])
            J[i][j] = I(max(t.lo, J[i][j].lo), min(t.hi, J[i][j].hi))
    A = [row[1:] for row in J]
    C, q = precondition(A)
    err = max(u.mag() for u in apply(C, residual(data["c0"]))) / (1 - q)
    X = R / 4
    factor = max(v.mag() for v in apply(C, [r[0] for r in J]))
    need(err + factor * X / (1 - q) < R, "graph not inside")
    # Mean value estimate of the centre Jacobian at the exact zero with fixed x.
    J0 = diff(data["gc"])
    for k in range(3):
        for i in range(4):
            J0[k][i] += I(-err, err) * sum(u.mag() for u in H[k][i][1:])
    slope0 = tangent(J0)[2]
    v = tangent(J)
    curv = solve(A, [-dot(v, apply(h, v)) for h in H])
    m2 = -curv[1]
    need(m2.lo > 0 and slope0.mag() < m2.lo * X, "no critical point")
    dx = slope0.mag() / m2.lo
    need(all(dx * u.mag() + err < Q(1, 10**18) for u in v), "critical displacement")
    mc = I(z[2] - err, z[2] + err + slope0.mag() ** 2 / (2 * m2.lo))
    margin = m2.lo * (X - dx) ** 2 / 2
    # The integral I and its first partials are direct outputs from the wide flight.
    x, y, m = [inside(t, R) for t in z[:3]]
    e = energy(x, y, m)
    need(e.lo > 0, "energy")
    v[2] = I(-1, 1) * (slope0.mag() + m2.hi * X)
    de = -18 * m * (x + y * v[1]) / (2 + m) + v[2] * (
        2 - 18 * (x * x + y * y) / ((2 + m) * (2 + m))
    )
    dI = de * wide["I0"] / (2 * e.sqrt()) + e.sqrt() * dot(
        v, [wide[f"I{i}"] for i in (1, 2, 3, 4)]
    )
    power = Q(4, 3) * dI * (2 / m2).sqrt()
    return dict(q=q, err=err, dx=dx, mc=mc, margin=margin, m2=m2, dI=dI, jac=A, power=power)


def first(J, j):
    return [J[f"z{i}{j}"] for i in range(8)]


def spectrum(data, m, regular=True):
    U = [[data[f"z{i}{j + 1}"] for j in range(8)] for i in range(8)]
    metric = [I(1), I(1), m / (2 + m), m / (2 + m)]
    signs = (1, 1, -1, -1, -1, -1, 1, 1)
    # Inverse from the Jacobi symplectic form.
    inv = [
        [
            U[j ^ 4][i ^ 4] * metric[j % 4] / metric[i % 4] * (1 if (i ^ j) < 4 else -1)
            for j in range(8)
        ]
        for i in range(8)
    ]
    unity = matmul(inv, U)
    need(
        all(
            v.lo <= int(i == j) <= v.hi
            for i, row in enumerate(unity)
            for j, v in enumerate(row)
        ),
        "symplectic inconsistency",
    )
    P = matmul(
        [[v * signs[i] * signs[j] for j, v in enumerate(row)] for i, row in enumerate(inv)], U
    )
    # Deflate four redundant unit factors using the second elementary coefficient.
    tr = sum(P[i][i] for i in range(8))
    el = sum(P[i][i] * P[j][j] - P[i][j] * P[j][i] for i in range(8) for j in range(i))
    s = tr - 4
    product = el - 8 - 4 * s
    gap = (s * s - 4 * product).sqrt()
    z1, z2 = (s + gap) / 2, (s - gap) / 2
    need(z1.lo > z2.hi and z2.mag() < 2, "indistinct modes")
    need(not regular or z1.lo > 2 or z1.mag() < 2, "unresolved spectrum")
    return (z1, z2)


def regular(i, z, data):
    M = data[f"l{i}"]
    center = data[f"c{i}"]
    J = [[3 * M[f"z{k}7"], 3 * M[f"z{k}8"], M[f"a{k}0"]] for k in F]
    near = i >= 6
    C, q = precondition(J)
    mw = 0 if near else Q(2) ** -82
    f = residual(center)
    rhs = apply(C, f)
    if mw:
        # Bound the mass displacement after preconditioning to avoid wrapping.
        D = apply(C, [data[f"g{i}"][f"z{k}3"] for k in F])
        rhs = [a + I(-mw, mw) * d for a, d in zip(rhs, D, strict=True)]
    correction = max(v.mag() for v in rhs) / (1 - q)
    radius = Q(2) ** (-162 if near else -70)
    need(correction < radius, "failed individual inclusion")
    x, y, h = [inside(z[k], correction) for k in (0, 1, 3)]
    m = inside(z[2], mw)
    E = energy(x, y, m)
    T = 2 * h * E * E.sqrt()
    modes = spectrum(M, m)
    return dict(
        T=T,
        z=modes,
        q=q,
        dx=correction,
        clearance=E * I(M["distance2"].lo).sqrt(),
        mass=m,
        xyz=(x, y, h),
    )


def det(A):
    return sum(
        A[0][j]
        * (A[1][(j + 1) % 3] * A[2][(j + 2) % 3] - A[1][(j + 2) % 3] * A[2][(j + 1) % 3])
        for j in range(3)
    )


def index_law(z, rec, jac, curvature):
    # Enclose the second reciprocal index and evaluate the reduced determinant identity.
    x, y, m = [inside(q, Q(2) ** -45) for q in z[:3]]
    alpha = m / (2 + m)
    e = energy(x, y, m)
    s1, s2 = spectrum(rec, m, False)
    need(s1.lo > 1 and s1.hi < 3, "wrong critical index")
    a, b, u, v = [rec[f"z{k}0"] for k in (0, 1, 6, 7)]
    norm2 = a * a + b * b
    need(a.hi < 0 and b.hi < 0 and v.lo > 0, "endpoint chart")

    def project(t):
        angle = (a * t[1] - b * t[0]) / norm2
        return (t[6] + v * angle, t[7] - u * angle)

    w = project(
        [i - 3 * y * alpha * j for i, j in zip(first(rec, 3), first(rec, 6), strict=True)]
    )
    t = project(first(rec, 5))
    B = w[0] * t[1] - w[1] * t[0]
    U = Q(1, 2) + 2 * m
    ratio = 16 * B * det(jac) * e * norm2 * norm2.sqrt() / (9 * U * b * (3 * y) * (2 - s2))
    lo, hi = curvature.lo, curvature.hi
    coeff = ratio * I(lo, hi) * (2 / curvature).sqrt()
    return coeff, B, det(jac), s1, s2


def evaluate(records):
    z = read_launches()
    expect = {t[0] for t in profiles()}
    need(set(records) == expect, "missing or extra record")
    data = {p[0]: parse(records[p[0]], p, z[p[1]]) for p in profiles()}
    g = graph(z[0], data)
    mc = g["mc"]
    limit = Q(1, 10**28)
    need(g["margin"] > limit, "insufficient graph")
    need(Q("5.86350") < g["power"].lo <= g["power"].hi < Q("5.86359"), "clock coefficient")
    need(mc.lo > z[6][2] and mc.hi < Q("1.000040300578287262126893018875"), "critical mass")
    coeff, B, A, s1, s2 = index_law(z[0], data["ls"], g["jac"], g["m2"])
    need(Q("0.87857") < coeff.lo <= coeff.hi < Q("0.88508"), "spectral coefficient")
    # For the real reciprocal pair, the two distances from one are
    # sqrt(delta+delta^2/4) plus or minus delta/2, delta=s_1-2.
    shift = coeff.hi * Q(1, 10**7) / 2
    need((Q("0.937") + shift) ** 2 < coeff.lo, "multiplier lower bound")
    need((Q("0.941") - shift) ** 2 > coeff.hi + shift**2, "multiplier upper bound")
    report = dict(
        critical_mass=decimals(mc, 42),
        center=[str(v) for v in z[0]],
        critical_x=decimals(inside(z[0][0], g["dx"]), 32),
        curvature=decimals(g["m2"], 12),
        graph_norm_upper=decimals(I(g["q"]), 15)[1],
        margin_lower=decimals(I(g["margin"]), 36)[0],
        action_derivative=decimals(g["dI"], 12),
        clock_coefficient=decimals(g["power"], 12),
        alternating_minor=decimals(B, 12),
        regular_minor=decimals(A, 12),
        indices_on_graph=[decimals(a, 10) for a in (s1, s2)],
        index_coefficient=decimals(coeff, 12),
        pairs=[],
    )
    for i in (2, 4, 6):
        left, right = (regular(j, z[j], data) for j in (i, i + 1))
        gap = left["T"] - right["T"]
        need(gap.lo > 0 and z[i][2] == z[i + 1][2], "wrong period or mass")

        def row(t):
            return dict(
                period=decimals(t["T"], 58),
                indices=[decimals(k, 28) for k in t["z"]],
                radius_upper=decimals(I(t["dx"]), 59)[1],
                distance_lower=decimals(t["clearance"], 14)[0],
                norm_upper=decimals(I(t["q"]), 20)[1],
                root=[decimals(w, 58) for w in t["xyz"]],
            )

        need(left["z"][0].lo > 2 and right["z"][0].mag() < 2, "spectral split")
        result = dict(
            mass=str(z[i][2]),
            mass_radius_bits=82 if i < 6 else 0,
            left=row(left),
            right=row(right),
            gap=decimals(gap, 60),
        )
        if i == 6:
            u = mc - z[i][2]
            need(0 < u.lo and u.hi < limit, "mass strip")
            xc = inside(z[0][0], g["dx"])
            need(left["xyz"][0].hi < xc.lo and right["xyz"][0].lo > xc.hi, "branch labels")
            for t in (left, right):
                for k, j in enumerate((0, 1, 3)):
                    need(
                        (t["xyz"][k] - z[0][j]).mag() < Q(2) ** (-47 if j == 0 else -45),
                        "outside graph",
                    )
            for val, interval in (
                (gap / (u * u.sqrt()), g["power"]),
                ((left["z"][0] - 2) / u.sqrt(), coeff),
                ((2 - right["z"][0]) / u.sqrt(), coeff),
            ):
                need(interval.lo < val.lo <= val.hi < interval.hi, "direct comparison failed")
            result.update(
                scaled_gap=decimals(gap / (u * u.sqrt()), 14),
                scaled_left_index=decimals((left["z"][0] - 2) / u.sqrt(), 14),
                scaled_right_index=decimals((2 - right["z"][0]) / u.sqrt(), 14),
            )
        report["pairs"].append(result)
    return report


def distinct(pairs):
    v = {}
    for k, a in pairs:
        need(k not in v, "duplicate key")
        v[k] = a
    return v


def load(name):
    return json.loads((HERE / name).read_bytes(), object_pairs_hook=distinct)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    group = ap.add_mutually_exclusive_group()
    group.add_argument(
        "--integrate", action="store_true", help="recompute every fixed-point flight"
    )
    group.add_argument(
        "--closest",
        action="store_true",
        help="recompute both closest regular inclusions and their linear types",
    )
    a = ap.parse_args()
    z = read_launches()
    rows = load("records.json")
    count = 0
    for job in profiles():
        if a.integrate or (a.closest and job[1] >= 6):
            fresh = run(z[job[1]], job)
            need(fresh == rows[job[0]], "flight changed")
            count += 1
    result = evaluate(rows)
    need(result == load("result.json"), "summary mismatch")
    print("Rebuilt", count, "of", len(rows), "flights. The rest are assumed.")
    print("Critical mass", *result["critical_mass"])
    print("Period coefficient", *result["clock_coefficient"])
    print("Index coefficient", *result["index_coefficient"])
    for k in result["pairs"]:
        print(k["mass"], *k["gap"])


if __name__ == "__main__":
    main()
