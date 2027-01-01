"""Arithmetic replay for a fold of zero-momentum symmetric Euler returns."""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "arb_mass"))
from rational import Interval as I  # noqa: E402
from rational import multiply, norm, require  # noqa: E402


def text_num(x, lower, places):
    k = math.floor(x * 10**places) if lower else math.ceil(x * 10**places)
    a, b = divmod(abs(k), 10**places)
    return ("-" if k < 0 else "") + str(a) + "." + str(b).zfill(places)


def bounds(x, k=18):
    return [text_num(x.lo, True, k), text_num(x.hi, False, k)]


def parse(raw, profile, n):
    header, *rows, stop = raw.splitlines()
    h = header.split()
    if n == 3:
        require(
            h[:4] == ["eight", "1", *map(str, profile)]
            and h[4] == "3123"
            and 0 < int(h[5]) < 1201
            and len(h) == 6,
            "event header",
        )
    else:
        require(h == ["fold", "1", *map(str, profile), "3123"], "fold header")
    require(stop == "success", "incomplete")
    req = set("gap2 rest transverse angle lever".split())
    req.update("x" + str(i) for i in range(n)) if n == 4 else req.update(
        "x y t mass q defect energy derivative trace trace2 time".split()
    )
    if n == 4:
        req.add("bound")
    if n == 4 and profile[0] == 96:
        req.update(f"Z{i}{j}" for i in range(8) for j in range(5))
    req.update("F" + str(i) for i in range(n))
    req.update(f"{a}{i}{j}" for a in "CJ" for i in range(n) for j in range(n))
    rec = {}
    for line in rows:
        key, m, e, r, s = line.split()
        require(key in req and key not in rec, "unexpected entry")
        a, b, c, d = [int(k, 16) for k in [m, e, r, s]]
        require(c >= 0 and max(abs(b), abs(d)) <= 5000, "bad dyadic")
        val = a * Q(2) ** b
        err = c * Q(2) ** d
        rec[key] = I(val - err, val + err)
    require(set(rec) == req, "missing entry")
    for k in "gap2 rest transverse angle lever".split():
        require(rec[k].lo > 0, "unresolved geometry")

    def mat(a):
        return [[rec[f"{a}{i}{j}"] for j in range(n)] for i in range(n)]

    C = mat("C")
    J = mat("J")
    f = [[rec[f"F{i}"]] for i in range(n)]
    require(all(z.lo == z.hi for row in C for z in row), "wide inverse")
    q = contraction(C, J)
    d = norm(multiply(C, f))
    rad = Q(2) ** (-profile[-1 if n == 4 else 0])
    require(q + d / rad < 1, "contraction failure")
    return rec, J, f, d / (1 - q)


def contraction(c, j):
    a = multiply(c, j)
    for i, row in enumerate(a):
        row[i] -= 1
    return norm(a)


def det(a):
    return sum(
        a[0][j]
        * (a[1][(j + 1) % 3] * a[2][(j + 2) % 3] - a[1][(j + 2) % 3] * a[2][(j + 1) % 3])
        for j in range(3)
    )


def inv(a):
    adj = [
        [
            a[(j + 1) % 3][(i + 1) % 3] * a[(j + 2) % 3][(i + 2) % 3]
            - a[(j + 1) % 3][(i + 2) % 3] * a[(j + 2) % 3][(i + 1) % 3]
            for j in range(3)
        ]
        for i in range(3)
    ]
    return [[v / det(a) for v in row] for row in adj]


def point(x):
    return I((x.lo + x.hi) / 2)


def graph(broad, narrow):
    r, j, f, _ = parse(broad, [96, 34, 45], 4)
    for k in range(4):
        require(r[f"x{k}"].lo == r[f"x{k}"].hi, "fold centre")
    s, _, _, delta = parse(narrow, [172, 36, 78], 4)
    R = Q(2) ** -45
    half = R / 4
    small = [s[f"x{i}"] + I(-delta, delta) for i in range(4)]
    center = [r[f"x{i}"] for i in range(4)]
    require(
        all((x - y).abs_upper() < R for x, y in zip(small, center, strict=True)),
        "different folds",
    )
    xt = (small[0] - center[0]).abs_upper()
    require(xt < half, "fold inside graph")
    A = [row[1:] for row in j[:3]]
    col = [[row[0]] for row in j[:3]]
    C = inv([[point(v) for v in row] for row in A])
    rho = contraction(C, A)
    incline = norm(multiply(C, col))
    require(norm(multiply(C, f[:3])) + incline * half + rho * R < R, "incomplete graph")
    tangent = [I(1)] + [-r[0] for r in multiply(inv(A), col)]
    slope = sum(t * s for t, s in zip(tangent, j[3], strict=True))
    ratio = slope / det(A)
    require(ratio.hi < 0, "not a simple maximum")
    margin = -ratio.hi * (half - xt) ** 2 / 2
    return small, tangent, ratio, margin, det(A), center


def cusp(broad, narrow):
    s, tangent, curvature, margin, _, _ = graph(broad, narrow)
    a, _, _, _ = parse(broad, [96, 34, 45], 4)
    # Uniform derivative and normal form on the entire graph.
    xrad = Q(2) ** -47
    s = [a[f"x{i}"] + I(-1, 1) * Q(2) ** -45 for i in range(4)]
    x, y, m, h = s
    tangent[2] = I(-1, 1) * 2 * xrad * curvature.abs_upper()
    require(a["gap2"].lo > Q(62, 100) ** 2, "coarse distance")
    q = [a[f"Z{i}0"] for i in range(8)]
    F = [sum(tangent[j] * a[f"Z{i}{1 + j}"] for j in range(4)) for i in range(8)]
    dm = [a[f"Z{i}3"] for i in range(8)]
    e = 2 * m + Q(1, 2) - 9 * m * (x.square() + y.square()) / (2 + m)
    em = 2 - 18 * (x.square() + y.square()) / (m + 2).square()
    ex = -18 * m * (x + y * tangent[1]) / (2 + m) + em * tangent[2]
    require(
        m.lo >= 1
        and m.hi < Q(101, 100)
        and h.hi < Q(316, 100)
        and e.lo > 1
        and e.hi < 4
        and em.abs_upper() < 4
        and x.hi < 1
        and y.hi < 1,
        "comparison hypothesis",
    )
    # At the terminal Euler fixed set the shape sum and velocity difference vanish.
    acc = I(0)
    for j in (0, 1):
        lm = (dm[4 + j] - dm[6 + j]) / e.sqrt()
        direction = (ex * (q[j] - q[j + 2]) + e * (F[j] - F[j + 2])) / 2
        p = (
            m
            / (2 + m)
            / e.sqrt()
            * (
                F[4 + j]
                + F[6 + j]
                + (2 * tangent[2] / (m * (m + 2)) - ex / (2 * e)) * (q[4 + j] + q[6 + j])
            )
        )
        u = e * (dm[j] + dm[2 + j]) / 2
        acc += lm * direction - p * u
    acc += tangent[2] * I(-(10**12), 10**12)
    coeff = Q(4, 3) * acc * (I(-2) / curvature).sqrt()
    return acc, coeff


MASSES = ["1", "1.00003", "1.000040300578287262126893018854"]
ABOVE = "1.000040300578287262126893018875"


def decision(m, small, margin, center):
    crit = small[2]
    if abs(m - center[2].lo) >= Q(2) ** -45:
        return "outside"
    if m > crit.hi:
        return "none"
    if crit.hi - margin < m < crit.lo:
        return "two"
    return "unresolved"


def cap():
    # Coarse bound on the derivative of the mass integrand away from closure.
    d, T = Q(62, 100), Q(316, 100)
    require(2 * Q(501, 100) / d**3 < 49 and 1 / d**2 < 3, "field")
    require(Q(10000, 1) ** 10000 < (5 * 10**9) * (10000 - 7 * T) ** 10000, "exponential")
    v = 5 + Q(401, 100) * T / d**2
    dv = Q(3, 7) * (5 * 10**9)
    w = 2 * v / 3
    dw = 2 * dv / 3 + 2 * v / 9
    require(
        T * (2 * (w * w / 2 + 2 / d) + 2 * (w * dw + 2 * dv / (7 * d**2))) < 10**12,
        "partial upper",
    )


def physical(row, index, left):
    tag = ("left-" if left else "right-") + str(index + 1)
    a = row["arguments"]
    profile = [156, 0] if index == 2 else [60, 82]
    require(
        row["name"] == tag and a[0] == MASSES[index] and a[4:] == list(map(str, profile)),
        "profile",
    )
    r, _, _, err = parse(row["receipt"], profile, 3)
    m = r["mass"]
    mid = Q(a[0])
    width = Q(2) ** -profile[1] if profile[1] else 0
    require(
        m.lo <= mid - width <= mid + width <= m.hi
        and m.abs_upper() <= Q("1.01")
        and m.hi - m.lo < 2 * width + Q(1, 2**89),
        "mass mismatch",
    )
    x, y, t = [r[k] + I(-err, err) for k in ("x", "y", "t")]
    for j, k in enumerate(("x", "y", "t"), 1):
        require((r[k] - Q(a[j])).abs_upper() < Q(1, 2**300), "launch mismatch")
    e = 2 * m + Q(1, 2) - 9 * m * (x.square() + y.square()) / (m + 2)
    require(e.lo > 0 and r["energy"].overlaps(e), "energy")
    T = 2 * t * e * e.sqrt()
    require(r["time"].overlaps(T), "clock")
    area = r["trace"] - 4
    discr = 2 * r["trace2"] - area.square()
    z1 = (area + discr.sqrt()) / 2
    z2 = (area - discr.sqrt()) / 2
    require(
        discr.lo > 0 and z2.abs_upper() < 2 and (z1.lo > 2 if left else z1.abs_upper() < 2),
        "spectrum",
    )
    require(r["derivative"].lo > 0, "stationarity")
    return dict(
        name=tag,
        mass=a[0],
        mass_radius_bits=profile[1],
        half_word="312",
        word="312312",
        x=bounds(x, 53),
        y=bounds(y, 53),
        half=bounds(t, 53),
        period=bounds(T, 53),
        indices=[bounds(z1, 24), bounds(z2, 24)],
        dTdm=bounds(r["derivative"], 6),
        distance_lower=text_num((e * r["gap2"].sqrt()).lo, True, 8),
        linear="unstable" if left else "simple_elliptic",
    ), (x, y, t, T)


def study(rows):
    require(len(rows) == 8, "incomplete study")
    cap()
    for i, (label, params) in enumerate(
        [("broad", ["96", "34", "45", "0"]), ("sharp", ["172", "36", "78", "0"])]
    ):
        a = rows[i]["arguments"]
        require(rows[i]["name"] == label and a[4:] == params, "fold profile")
        r, _, _, _ = parse(rows[i]["receipt"], [int(z) for z in params[:-1]], 4)
        for j, x in enumerate(a[:4]):
            require((r["x" + str(j)] - Q(x)).abs_upper() < Q(1, 2**216), "fold arguments")
    u, v = (a["receipt"] for a in rows[:2])
    small, _, curve, margin, minor, center = graph(u, v)
    d, coeff = cusp(u, v)
    require(
        curve.lo > Q("-5.64")
        and curve.hi < Q("-5.21")
        and coeff.lo > Q("5.23")
        and coeff.hi < Q("6.52"),
        "fold constants",
    )
    require(
        decision(Q(MASSES[2]), small, margin, center) == "two"
        and decision(Q(ABOVE), small, margin, center) == "none",
        "mass targets",
    )
    examples = []
    for i in range(3):
        left, L = physical(rows[2 + 2 * i], i, True)
        right, R = physical(rows[3 + 2 * i], i, False)
        gap = L[-1] - R[-1]
        require(gap.lo > 0, "period overlap")
        examples.append(dict(left=left, right=right, gap=bounds(gap, 57)))
        if i == 2:
            for z in (L, R):
                for j, k in enumerate([0, 1, 3]):
                    require(
                        (z[j] - center[k]).abs_upper() < Q(2) ** (-47 if j == 0 else -45),
                        "outside graph",
                    )
            require(L[0].hi < small[0].lo and R[0].lo > small[0].hi, "fold branch ordering")
            distance = small[2] - Q(MASSES[2])
            ratio = gap / (distance * distance.sqrt())
            require(coeff.lo < ratio.lo <= ratio.hi < coeff.hi, "cusp comparison")
            examples[-1]["scaled_gap"] = bounds(ratio, 10)
    return dict(
        critical_box=[bounds(x, 36) for x in small],
        graph_center=[x.endpoints()[0] for x in center],
        minor=bounds(minor, 8),
        slope_ratio=bounds(curve, 8),
        mass_margin_lower=text_num(margin, True, 34),
        action_derivative=bounds(d, 8),
        clock_factor=bounds(coeff, 8),
        above_mass=ABOVE,
        examples=examples,
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--mass", type=Q, help="exact rational or decimal third mass for the local count"
    )
    ap.add_argument("--integrate", action="store_true")
    a = ap.parse_args()
    rows = json.loads((HERE / "receipts.json").read_bytes())
    if a.integrate:
        for i, row in enumerate(rows):
            exe = HERE / "build" / ("fold" if i < 2 else "flight")
            row["receipt"] = subprocess.run(
                [exe, *row["arguments"]], check=True, text=True, capture_output=True
            ).stdout
    result = study(rows)
    if not a.integrate:
        require(result == json.loads((HERE / "results.json").read_bytes()), "table mismatch")
    print("Reintegrated." if a.integrate else "Stored numerical enclosures assumed.")
    print("Critical mass", *result["critical_box"][2])
    print("Gap coefficient", *result["clock_factor"])
    for x in result["examples"]:
        print(x["left"]["mass"], *x["gap"])
    if a.mass is not None:
        small, _, _, margin, _, center = graph(rows[0]["receipt"], rows[1]["receipt"])
        print("Local Euler count:", decision(a.mass, small, margin, center))


if __name__ == "__main__":
    main()
