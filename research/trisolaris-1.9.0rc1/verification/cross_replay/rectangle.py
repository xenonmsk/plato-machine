"""Verify parameter boxes using the eccentricity instead of the radial projection."""

import json
import subprocess

from replay import AXES, HERE, B, Q, column, inverse, multiply, parse, require

CASES = [
    (3, 1, 217, "1.989", "2.017", 6, 4, ("5e-6", "1e-7", "4e-7", "5e-5")),
    (2, 1, 978, "2.9984", "3.0047", 3, 2, ("7e-7", "1e-8", "8e-8", "7e-6")),
    (3, 2, 2717, "0.999", "1.0013", 2, 1, ("1e-7", "1e-9", "4e-8", "1e-6")),
]


def fit(case, row, sign):
    a, b, p = case[:3]
    cm = 6 - a - b
    knots = []
    for k in [p, p + 1]:
        (r,) = [
            r
            for r in json.loads((HERE.parent / "asymmetric/receipts.json").read_bytes())
            if r["inputs"][:5] == [a, b, cm, k, sign]
        ]
        z = []
        for s in r["raw"].splitlines():
            if s.startswith("z"):
                name, m, e, rad, _ = s.split()
                require(name == f"z{len(z)}" and rad == "0", "anchor")
                z.append(Q(int(m, 16)) * Q(2) ** int(e, 16))
        knots.append(z)
    x, y = knots
    j = 2 if sign == 1 else 6
    h = row["local"][0]["center"]
    z = [Q(n, 2**202) for n in h[j : j + 4]]
    c = Q(h[1], 2**202)
    return x, [y[i] - x[i] for i in AXES], [(z[i] - x[i]) / (c - cm) for i in AXES]


def where(case, coeff, q, c, rad):
    a, b, p = case[:3]
    z, dq, dc = coeff
    return [
        z[i] + dq[i] * (q - p) + dc[i] * (c - (6 - a - b)) + B(-rad[i], rad[i]) for i in AXES
    ]


def cell(case, coeff, i, j):
    a, b, p, lo, h, n, m, r = case
    V = (Q(h) - Q(lo)) / m
    q = B(p + Q(i, n), p + Q(i + 1, n))
    c = B(Q(lo) + j * V, Q(lo) + (j + 1) * V)
    return [q, c, *where(case, coeff, q, c, list(map(Q, r)))]


def text_inputs(a, b, s, box, k):
    args = [a, b, s, k]
    for v in box:
        center = (v.lo + v.hi) / 2
        width = (v.hi - v.lo) / 2 if k else Q(0)
        args.extend([center.numerator, center.denominator, width.numerator, width.denominator])
    return " ".join(map(str, args)) + "\n"


def integrate(a, b, s, box):
    return [
        subprocess.run(
            [HERE / "build/wide"],
            input=text_inputs(a, b, s, box, k),
            capture_output=True,
            text=True,
            check=True,
        ).stdout
        for k in range(2)
    ]


def check(case, coeff, box, sign, raw, debug=False):
    a, b, p, lo, h, n, m, r = case
    rho = list(map(Q, r))
    q, c, v, w, e, t = box
    M = a + b
    require(
        q.lo > 100
        and c.lo > 0
        and v.lo > 0
        and (w * sign).lo > 0
        and 0 < e.lo < e.hi < Q(1, 2)
        and t.lo > 0,
        "box",
    )
    U = a * b + c * e * (a * (1 + e * b / M).inverse() + b * (1 - e * a / M).inverse())
    require(
        (U - v.square() * a * b / 2 - c / (c + M) * M * M * (w / e).square() / 2).lo > 0,
        "binding",
    )
    require((sign * (v * a * b / M + c / (c + M) * M * w / e.square())).lo > 0, "momentum")
    data0, data = [parse(x, a, b, sign, None, k) for k, x in enumerate(raw)]
    J = [[data[f"J{i}{j}"] for j in range(3)] + [data[f"h{i}"]] for i in AXES]
    C = inverse(J)
    R = [[B(i == j) - x for j, x in enumerate(row)] for i, row in enumerate(multiply(C, J))]
    Dq = [data[f"q{i}"] for i in AXES]
    Dc = [data[f"J{i}3"] for i in AXES]
    f = [data0[f"f{i}"] for i in AXES]
    center, dq, dc = coeff
    ratios = []

    def drag(v, z, t):
        return [
            u.abs_upper() * (t.hi - t.lo) / 2
            for u in column(C, [x + y for x, y in zip(column(J, v), z, strict=True)])
        ]

    mass = drag(dc, Dc, c)
    slope = drag(dq, Dq, q)
    for i in AXES:
        terms = [column(C, f)[i].abs_upper(), mass[i], slope[i]] + [
            w.abs_upper() * y for w, y in zip(R[i], rho, strict=True)
        ]
        if debug:
            print(i, [round(float(w / rho[i]), 5) for w in terms], flush=True)
        ratios.append(sum(terms) / rho[i])
    return max(ratios)
