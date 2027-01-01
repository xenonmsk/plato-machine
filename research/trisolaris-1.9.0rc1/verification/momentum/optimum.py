"""Maximize the time per relative turn on a fixed mass slice with a denominator cap."""

import argparse
import json

from census import ranks
from monotone import HERE, RADII, Box, Q, audit, require

# isort: split
from audit import PI, inspect
from audit import pair as decimal_pair

LIMITS = (100, 1000, 10000, 100000, 1000000, 10**9, 10**12, 10**15, 10**18, 10**21)


def neighbors(span, N):
    # Accelerated Stern-Brocot search. Strictly bracket the whole root interval.
    a, b, c, d = 0, 1, 1, 1
    while b + d <= N:
        med = Q(a + c, b + d)
        if med < span.lo:
            x, y = span.lo.numerator, span.lo.denominator
            steps = min((N - b) // d, (x * b - y * a - 1) // (y * c - x * d))
            a, b = a + c * steps, b + d * steps
        elif med > span.hi:
            x, y = span.hi.numerator, span.hi.denominator
            steps = min((N - d) // b, (y * c - x * d - 1) // (x * b - y * a))
            c, d = c + a * steps, d + b * steps
        else:
            return None
        require(steps >= 1, "stalled")
    require(
        b * c - a * d == 1
        and max(b, d) <= N < b + d
        and Q(a, b) < span.lo <= span.hi < Q(c, d),
        "Farey condition",
    )
    return Q(a, b), Q(c, d)


def constants():
    v = RADII[0]
    require((1 - v) ** 2 / (4 * Q(1042, 1000)) > Q(48, 100) ** 2, "lower speed")
    require(
        (1 + v) ** 2 * (1 + Q(81, 1000) / 4) / (4 * Q(958, 1000)) < Q(52, 100) ** 2,
        "upper speed",
    )
    require(
        Q(76, 1000) ** 3 > Q(1, 48) ** 2 and Q(76, 1000) * (1 + RADII[2]) < Q(81, 1000),
        "offset",
    )
    rate = Q(6077, 10000) * 16
    require(Q(314, 100) * Q(48, 100) * rate / (2 * (1 + rate / 49)) > 6, "quadratic loss")


def direct(data, z):
    p, j = z.denominator - z.numerator, z.numerator
    steps, power = (144, 224) if p > 100000 else (80, 112)
    rec = inspect(data, (p, -j, steps, power), fixed=Q(1, 8))
    v, w, e, h = [Box(t - rec["posterior"], t + rec["posterior"]) for t in rec["center"]]
    r = Q(-j, p)
    V, W, M, T = RADII
    cube = e * e * e / (Q(16, 17) * r * r)
    require(
        (v - 1).abs_upper() < V
        and (w / r - 1).abs_upper() < W
        and (1 - M) ** 3 < cube.lo <= cube.hi < (1 + M) ** 3
        and (h - PI / (2 * (1 - r))).abs_upper() < T,
        "failed family identification",
    )
    return rec["period"] / z.denominator


def optimize(s, N):
    require(type(N) is int and N >= 1, "positive integer cap")
    require(0 < s.lo <= s.hi < Q(1, 49), "interior root")
    if N < 49:
        return dict(cap=N, status="empty")
    pair = neighbors(s, N)
    if pair is None:
        return dict(cap=N, status="unresolved rotation")
    left, right = pair
    intervals = []
    for z in pair:
        if not 0 < z <= Q(1, 49):
            continue
        a, b = min(s.lo, z), max(s.hi, z)
        dl, du = (s - z).abs_lower(), (s - z).abs_upper()
        below = Q(6077, 30000) / (b * (1 - b))
        above = Q(13913, 30000) / (a * (1 - a))
        L = max(6 * dl**2, Q(314, 100) * Q(48, 100) * below * dl**2 / (2 * (1 + below * du)))
        U = (
            Q(22, 7) * Q(52, 100) * above * du**2 / (2 * (1 - above * du))
            if above * du < 1
            else None
        )
        intervals.append((z, L, U))
    candidates = [
        dict(
            rotation=str(z), loss_lower=str(lower), loss_upper=str(h) if h is not None else None
        )
        for z, lower, h in intervals
    ]
    if N in LIMITS[:4] or N == 10**15:
        raw = json.loads((HERE / "sample/maxima.json").read_bytes())
        i = LIMITS.index(N) * 2
        if N == 10**15:
            raw = json.loads((HERE / "sample/long.json").read_bytes())
            i = 0
        gap = direct(raw[i], left) - direct(raw[i + 1], right)
        require(not gap.contains(0), "unresolved direct gap")
        z = left if gap.lo > 0 else right
        p = z.denominator - z.numerator
        for v, lo, hi in intervals:
            require(
                v == z
                or hi is None
                or all(hi >= loss for other, loss, _ in intervals if other == z),
                "contradictory selection",
            )
        return dict(
            cap=N,
            status="unique maximum",
            windings=[p, -z.numerator, -z.numerator],
            candidates=candidates,
            left_minus_right=decimal_pair(gap, 69 if N == 10**15 else 30),
        )
    for z, lower, h in intervals:
        if all(t == z or (h is not None and h < low) for t, low, _ in intervals):
            p = z.denominator - z.numerator
            return dict(
                cap=N,
                status="unique maximum",
                windings=[p, -z.numerator, -z.numerator],
                candidates=candidates,
            )
    return dict(cap=N, status="two candidates", candidates=candidates)


def study():
    audit()
    constants()
    u = ranks()[Q(1, 8)]
    return u / (1 + u)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--through", type=int, help="maximum relative turns in a least labelled period"
    )
    args = ap.parse_args()
    s = study()
    if args.through is not None:
        print(json.dumps(optimize(s, args.through), indent=2))
    else:
        for cap in LIMITS:
            z = optimize(s, cap)
            print(cap, z["status"], z.get("windings"))
