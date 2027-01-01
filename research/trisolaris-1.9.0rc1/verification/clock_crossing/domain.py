"""Affine tubes for both winding senses on the full parameter rectangles."""

import json
from hashlib import sha256

from bridge import (
    HERE,
    B,
    Q,
    S,
    apply,
    inverse,
    need,
    parse,
    period,
    pi,
    query,
    solve,
    tan_box,
)


def raw_launch(row):
    raw = row["raw"]
    need(sha256(raw.encode()).hexdigest() == row["sha256"], "source")
    center = []
    for line in raw.splitlines():
        if line.startswith("z"):
            name, m, e, rad, _ = line.split()
            need(name == f"z{len(center)}" and rad == "0", "launch")
            center.append(Q(int(m, 16)) * Q(2) ** int(e, 16))
    need(len(center) == 4, "coordinates")
    return center


def anchors(a, b, p, n):
    rows = json.loads((HERE.parent / "asymmetric/receipts.json").read_bytes())
    return [
        raw_launch(next(r for r in rows if r["inputs"][:5] == [a, b, 6 - a - b, k, n]))
        for k in (p, p + 1)
    ]


def fit(a, b, p, n, raw):
    x, y = anchors(a, b, p, n)
    cm = 6 - a - b
    cut = 1 if n == 1 else 5
    z = [Q(t, S) for t in raw[cut + 1 : cut + 5]]
    c = Q(raw[1], S)
    return (
        x,
        [v - u for u, v in zip(x, y, strict=True)],
        [(v - u) / (c - cm) for u, v in zip(x, z, strict=True)],
    )


def sheet(a, b, p, n, pars, radii, q, c, raw=None, debug=False):
    x, dq, dc = pars

    def mid(b):
        return (b.l + b.r) / 2

    center = [
        u + (mid(q) - p) * w + (mid(c) - (6 - a - b)) * v
        for u, w, v in zip(x, dq, dc, strict=True)
    ]
    area = [
        v + (q - p) * w + (c - (6 - a - b)) * z + B(-r, r)
        for v, w, z, r in zip(x, dq, dc, radii, strict=True)
    ]
    need(area[2].l > 0 and area[2].r < Q(1, 2) and c.l > 0, "domain")
    need(area[3].l > 0 and area[0].l > 0 and (area[1] * n).l > 0, "initial directions")
    need(q.l >= 128 and tan_box(q, n).size() < Q(1, 4), "branch")
    clock, _ = period(a, b, q, n, area + [c], [B(0)] * 4)
    need(clock.l > 0, "binding")
    v, w, e, _ = area
    M = a + b
    angular = v * (a * b) / M + M * c * w / ((M + c) * e * e)
    need((angular * n).l > 0, "angular momentum sign")

    names = [
        query("anchor", a, b, mid(q), n, [B(y) for y in center + [mid(c)]]),
        query("wide", a, b, q, n, area + [c]),
    ]
    if raw is None:
        raw = [solve(v) for v in names]
    f, _, _, _ = parse(raw[0], False)
    _, J, A, L = parse(raw[1], True)
    tan = tan_box(q, n)
    slope = -pi() * n * (1 + tan * tan) / ((q - n) * (q - n))
    P = [slope * x for x in L]
    C = inverse(J)
    R = [
        [B(i == j) - sum((C[i][k] * J[k][j] for k in range(4)), B(0)) for j in range(4)]
        for i in range(4)
    ]

    # C(Jd+p) = d-(I-CJ)d+Cp. Preserve signs at the centre.
    def drag(d, t):
        return [(a - b + c).size() for a, b, c in zip(d, apply(R, d), apply(C, t), strict=True)]

    mass = drag(dc, A)
    freq = drag(dq, P)
    ratios = []
    for i, r in enumerate(radii):
        terms = [apply(C, f)[i].size(), freq[i] * (q.r - mid(q)), mass[i] * (c.r - mid(c))] + [
            R[i][j].size() * u for j, u in enumerate(radii)
        ]
        if debug:
            print(
                i,
                *[round(float(t / r), 4) for t in terms],
                "sum",
                float(sum(terms) / r),
                flush=True,
            )
        ratios.append(sum(terms) / r)
    return max(ratios), raw


CASES = [
    (3, 1, 217, "1.989", "2.017", 11, 6, ("5e-7", "1e-7", "4e-7", "5e-6")),
    (2, 1, 978, "2.9984", "3.0047", 4, 2, ("6e-8", "1e-8", "8e-8", "6e-7")),
    (3, 2, 2717, "0.999", "1.0013", 2, 1, ("1e-8", "1e-9", "4e-8", "1e-7")),
]


def mesh(case):
    a, b, p, left, right, N, K, r = case
    for i in range(N):
        for j in range(K):
            for n in (1, -1):
                q = B(p + Q(i, N), p + Q(i + 1, N))
                d = Q(right) - Q(left)
                c = B(Q(left) + d * j / K, Q(left) + d * (j + 1) / K)
                yield n, q, c, list(map(Q, r))
