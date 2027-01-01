"""Check affine continuation and the nine local clock intersections."""

import argparse
import json
import math
import sys
from fractions import Fraction as Q
from hashlib import sha256

from bridge import HERE, S, need, track
from domain import CASES, fit, mesh, sheet

sys.path.insert(0, str(HERE.parent / "asymmetric"))
from orbit import inspect  # noqa:E402

ARCHIVE = HERE / "receipts.json"
REPORT = HERE / "results.json"


def encode(x, d=36):
    def number(z):
        t, b = divmod(abs(z), 10**d)
        return ("-" if z < 0 else "") + str(t) + "." + str(b).zfill(d)

    return [number(y) for y in x.bounds(10**d)]


def decimal_between(lo, h):
    for j in range(1, 300):
        q = ((lo + h) / 2).limit_denominator(1 << j)
        if lo < q < h:
            return q
    raise ValueError("no rational")


def member(a, b, p, n, coef, radius, local):
    h, profile = local["center"], local["profile"]
    k = 2 if n == 1 else 6
    x, dq, dc = coef
    c = Q(h[1], S)
    q = Q(h[0], S)
    R, L, D = [Q(1, 2**t) for t in profile]
    for j, r in enumerate(radius):
        shift = x[j] + (q - p) * dq[j] + (c - (6 - a - b)) * dc[j] - Q(h[k + j], S)
        need(
            abs(shift) + R + L * abs(dc[j]) + D * abs(dq[j]) < r, "crossing misses affine tube"
        )


def identify(a, b, p, n, coef, radius):
    records = json.loads((HERE.parent / "asymmetric/receipts.json").read_text())
    x, dq, _ = coef
    for i in range(2):
        (row,) = [t for t in records if t["inputs"][:5] == [a, b, 6 - a - b, p + i, n]]
        proof = inspect(row["raw"], row["inputs"])
        for j, r in enumerate(radius):
            need(
                abs(x[j] + i * dq[j] - proof["center"][j]) + proof["radius"] < r,
                "original box disjoint",
            )


def transverse(row, case, index, fresh):
    a, b, k, lower, upper, *_ = case
    h, profile = row["center"], row["profile"]
    need(
        row["a"] == a
        and row["b"] == b
        and len(profile) == 3
        and all(type(t) is int and 42 <= t <= 92 for t in profile),
        "input",
    )
    p = Q(h[0], S)
    c = Q(h[1], S)
    if index == 1:
        need(k < p < k + 1 and c == 6 - a - b, "fixed masses")
    else:
        need(p == k + index // 2, "fixed ratio")
    _, cc, pp = profile
    L, D = [Q(1, 2**t) for t in (cc, pp)]
    need(Q(lower) < c - L and c + L < Q(upper), "mass rectangle")
    if index == 1:
        need(k < p - D and p + D < k + 1, "ratio rectangle")
    records = row["records"]
    need(
        len(records) == 2
        and all(len(t) == 2 and all(isinstance(v, str) for v in t) for t in records),
        "receipts",
    )
    data, cm, qm, gc, gq, T, Tc, Tq, gap = track(a, b, h, *profile, None if fresh else records)
    need(records == data, "fresh local flight differs")
    # An entire graph in a neighbourhood of the centre frequency.
    pad = gap.size() + D * gq.size()
    need(pad < gc.l * L, "graph may leave mass range")
    slope = -gq / gc
    shared = T + Tc * (cm - c) if index != 1 else T + Tq * (qm - p)
    need(shared.l > 0, "period")
    result = dict(
        q_center=str(p),
        c_center=str(c),
        mass_radius=str(L),
        ratio_radius=str(D),
        fixed_parameter="c" if index == 1 else "q",
        crossing_ratio_at_center_mass=encode(qm),
        crossing_mass_at_center_ratio=encode(cm),
        derivative_c=encode(gc),
        derivative_q=encode(gq),
        slope=encode(slope, 12),
        period_per_outer_revolution=encode(shared, 24),
    )
    if index == 1:
        # Exact rational ratios lead to closed examples on opposite sides.
        q0 = decimal_between(p - D, qm.l)
        q1 = decimal_between(qm.r, p + D)
        signs = []
        for q in (q0, q1):
            diff = (gap + (q - p) * gq) * q.denominator
            need(diff.l > 0 if q == q0 else diff.r < 0, "rational sign")
            signs.append(dict(inner=q.numerator, outer=q.denominator, gap=encode(diff, 50)))
        result.update(rational_examples=signs)
    else:
        result.update(
            fixed_windings=[int(p), 1],
            lower_mass_gap=encode(gap - L * gc, 55),
            upper_mass_gap=encode(gap + L * gc, 55),
        )
        need((gap - L * gc).r < 0 < (gap + L * gc).l, "opposite signs")
    return result


def run(records, fresh=False):
    report = []
    for case, record in zip(CASES, records, strict=True):
        a, b, p, lo, hi, *_ = case
        local = record["local"]
        need(len(local) == 3, "crossing count")
        outcomes = [transverse(row, case, j, fresh) for j, row in enumerate(local)]
        fits = {n: fit(a, b, p, n, local[0]["center"]) for n in (1, -1)}
        worst = 0
        for i, ((n, q, c, r), raw) in enumerate(zip(mesh(case), record["cells"], strict=True)):
            if i < 2:
                identify(a, b, p, n, fits[n], r)
                for row in local:
                    member(a, b, p, n, fits[n], r, row)
            need(len(raw) == 2 and all(isinstance(x, str) for x in raw), "cell receipts")
            v, flight = sheet(a, b, p, n, fits[n], r, q, c, None if fresh else raw)
            need(raw == flight and v < 1, "whole cover inclusion")
            worst = max(worst, v)
        report.append(
            dict(
                inner_masses=[a, b],
                q_range=[p, p + 1],
                third_mass=[lo, hi],
                oriented_cells=len(record["cells"]),
                row_upper_millionths=math.ceil(10**6 * worst),
                local=outcomes,
            )
        )
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--integrate", action="store_true")
    args = cli.parse_args()
    raw = ARCHIVE.read_bytes()
    expected = json.loads(REPORT.read_bytes())
    need(expected["sha256"] == sha256(raw).hexdigest(), "archive digest")
    summary = run(json.loads(raw), args.integrate)
    need(expected["studies"] == summary, "summary mismatch")
    print(
        "Reintegrated." if args.integrate else "Stored flow and derivative enclosures assumed."
    )
    for t in summary:
        print(
            t["inner_masses"],
            t["q_range"],
            t["third_mass"],
            t["oriented_cells"],
            t["row_upper_millionths"],
        )
        for r in t["local"]:
            print(
                r["fixed_parameter"],
                r["crossing_ratio_at_center_mass"]
                if r["fixed_parameter"] == "c"
                else r["crossing_mass_at_center_ratio"],
            )
