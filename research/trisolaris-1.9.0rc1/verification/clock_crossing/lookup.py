"""Find a pair of periodic solutions by exact masses and absolute winding counts."""

import argparse
import json
from fractions import Fraction as Q
from hashlib import sha256
from math import gcd

from bridge import B, S, need, period, track
from domain import CASES, fit, mesh
from verify import ARCHIVE, REPORT, encode, run


def launch(a, b, c, q, n, z, outer):
    # Body 2 lies to the right of body 1 and body 3 starts still farther right.
    v, w, e, h = z
    M = a + b
    H = M + c
    E = (
        a * b
        + c * e * (B(a) / (1 + e * b / M) + B(b) / (1 - e * a / M))
        - a * b * v * v / 2
        - w * w * M * M * c / (2 * H * e * e)
    )
    vx = v * (B(M) / E).sqrt()
    vy = w * (B(M) / E).sqrt() / e

    def reconstruct(x, y):
        return [
            encode(u, 34) for u in (-y * c / H - x * b / M, -y * c / H + x * a / M, y * M / H)
        ]

    T, _ = period(a, b, B(q), n, z + [B(c)], [B(0)] * 4)
    return dict(
        sense=n, period=encode(outer * T, 30), x=reconstruct(E, E / e), vy=reconstruct(vx, vy)
    )


def select(a, b, c, inner, outer, case, record):
    _, _, k, lo, hi, *_ = case
    q = Q(inner, outer)
    if not (k <= q <= k + 1 and Q(lo) <= c <= Q(hi)):
        return dict(status="outside verified rectangle", conclusion="unresolved")
    radii = next(mesh(case))[3]
    z = {}
    for n in (1, -1):
        x, dq, dc = fit(a, b, k, n, record["local"][0]["center"])
        z[n] = [
            u + v * (q - k) + w * (c - (6 - a - b)) + B(-r, r)
            for u, v, w, r in zip(x, dq, dc, radii, strict=True)
        ]
    gap = None
    for row in record["local"]:
        h = row["center"]
        R, L, D = [Q(1, 2**t) for t in row["profile"]]
        q0, c0 = Q(h[0], S), Q(h[1], S)
        if abs(q - q0) > D or abs(c - c0) > L:
            continue
        _, _, _, gc, gq, _, _, _, g = track(a, b, h, *row["profile"], row["records"])
        gap = (g + gc * (c - c0) + gq * (q - q0)) * outer
        for n, j in ((1, 2), (-1, 6)):
            z[n] = [Q(x, S) + B(-R, R) for x in h[j : j + 4]]
    result = dict(
        status="two local periodic solutions",
        source="stored interval enclosures",
        masses=[str(a), str(b), str(c)],
        absolute_windings=[inner, outer, outer],
        energy=-1,
        launches=[launch(a, b, c, q, n, z[n], outer) for n in (1, -1)],
        ordering="unresolved",
    )
    if gap:
        result["retrograde_minus_direct"] = encode(gap, 55)
        if gap.l > 0:
            result["ordering"] = "direct shorter"
        if gap.r < 0:
            result["ordering"] = "retrograde shorter"
    return result


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("a", type=int)
    args.add_argument("b", type=int)
    args.add_argument("c", type=Q)
    args.add_argument("inner", type=int)
    args.add_argument("outer", type=int)
    arg = args.parse_args()
    need(
        arg.inner > 0 and arg.outer > 0 and gcd(arg.inner, arg.outer) == 1 and arg.c > 0,
        "positive mass and primitive counts required",
    )
    raw = ARCHIVE.read_bytes()
    ref = json.loads(REPORT.read_bytes())
    need(sha256(raw).hexdigest() == ref["sha256"], "receipt digest")
    data = json.loads(raw)
    need(run(data) == ref["studies"], "inconsistent report")
    for case, rec in zip(CASES, data, strict=True):
        if case[:2] == (arg.a, arg.b):
            print(
                json.dumps(
                    select(arg.a, arg.b, arg.c, arg.inner, arg.outer, case, rec), indent=2
                )
            )
            return
    print(json.dumps(dict(status="outside verified mass set", conclusion="unresolved")))


if __name__ == "__main__":
    main()
