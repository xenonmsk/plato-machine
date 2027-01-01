"""Recover the four-variable Taylor polynomial and check conservation laws."""

import argparse
import itertools
import json
from fractions import Fraction as Q
from pathlib import Path

from flint import arb as B
from flint import arb_series as P
from flint import ctx
from transport import RAYS, outward, prepare, ray, require


def validate(report):
    require(report["format"] == "trisolaris.fixed-jet.v1", "schema")
    rows = report["results"]
    require(len(rows) == 20, "incomplete polarization table")
    scale = report["scale"]
    require(type(scale) is int and 0 < scale <= 10**400, "output scale")
    for key, row in zip(RAYS, rows, strict=True):
        require(row["indices"] == list(key) and row["direction"] == ray(*key), "ray mismatch")
        require(
            type(row["steps"]) is int
            and row["steps"] > 0
            and Q(row["minimum_distance_lower"]) > 0,
            "unresolved flight",
        )
        table = row["coefficients"]
        require(len(table) == 4 and all(len(t) == 8 for t in table), "dimensions")
        for t in table:
            for lo, hi in t:
                require(type(lo) is int and type(hi) is int and lo <= hi, "invalid bounds")
    return scale


def overlap(a, b):
    s, t = validate(a), validate(b)
    require(a["seed"] == b["seed"], "different initial boxes")
    for left, right in zip(a["results"], b["results"], strict=True):
        for x, y in zip(left["coefficients"], right["coefficients"], strict=True):
            for (u, v), (p, q) in zip(x, y, strict=True):
                require(p * s <= v * t and u * t <= q * s, "disjoint runs")


def invariant_checks(values, energy):
    bodies = []
    for i in (0, 2):
        bodies.append([P([r[i + j] for r in values], 4) for j in (0, 1, 4, 5)])
    bodies.append([-a - b for a, b in zip(*bodies, strict=True)])
    angular = P([])
    residual = P([-energy])
    for x, y, u, v in bodies:
        angular += x * v - y * u
        residual += (u * u + v * v) / 2
    for a, b in itertools.combinations(bodies, 2):
        x, y = a[0] - b[0], a[1] - b[1]
        d = x * x + y * y
        require(d[0] > 0, "distance")
        residual -= 1 / d.sqrt()
    for series in (residual, angular):
        require(
            all(series[j].is_finite() and series[j].contains(0) for j in range(4)),
            "energy or angular momentum mismatch",
        )


def polarize(values):
    # Directional coefficients already include 1/n!. Recover ordinary
    # monomial coefficients (without a further multinomial division).
    by_key = {key: values[key] for key in RAYS}
    terms = {(): by_key[0, 0, 0][0]}
    for i in range(4):
        for n in (1, 2, 3):
            terms[(i,) * n] = by_key[i, i, i][n]
    for i, j in itertools.combinations(range(4), 2):
        plus, minus = by_key[i, i, j], by_key[i, j, j]
        terms[i, j] = plus[2] - terms[i, i] - terms[j, j]
        terms[i, i, j] = (plus[3] - minus[3]) / 2 - terms[j, j, j]
        terms[i, j, j] = (plus[3] + minus[3]) / 2 - terms[i, i, i]
    for triple in itertools.combinations(range(4), 3):
        terms[triple] = (
            by_key[triple][3]
            - sum((by_key[i, i, j][3] for i, j in itertools.combinations(triple, 2)), B(0))
            + sum((terms[i, i, i] for i in triple), B(0))
        )
    for key, v in by_key.items():
        d = ray(*key)
        for n in range(4):
            y = B(0)
            for monomial, t in terms.items():
                if len(monomial) == n:
                    c = t
                    for j in monomial:
                        c = c * d[j]
                    y = y + c
            require(y.overlaps(v[n]), "inconsistent polarization")
    return terms


def audit(report):
    scale = validate(report)
    old = ctx.prec, ctx.cap
    try:
        ctx.prec, ctx.cap = 512, 4
        values = {}
        for key, row in zip(RAYS, report["results"], strict=True):
            _, s = prepare(report["seed"], key)
            energy = 3 * (s[0][4] ** 2 + s[0][5] ** 2) - B(5) / 2
            table = [
                [(B(lo) / scale).union(B(hi) / scale) for lo, hi in r]
                for r in row["coefficients"]
            ]
            invariant_checks(s, energy)
            invariant_checks(table, energy)
            values[key] = table
        outputs = [
            polarize({k: [a[o] for a in v] for k, v in values.items()}) for o in range(8)
        ]
        return dict(
            format="trisolaris.taylor.v1",
            seed=report["seed"],
            scale=scale,
            variables=["a", "b", "u", "v"],
            input_divisor=256,
            outputs=["q1x", "q1y", "q2x", "q2y", "v1x", "v1y", "v2x", "v2y"],
            monomials=[
                dict(indices=list(m), coefficients=[outward(c[m], scale) for c in outputs])
                for m in sorted(outputs[0], key=lambda t: (len(t), t))
            ],
            credit=report["credit"],
        )
    finally:
        ctx.prec, ctx.cap = old


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("report", type=Path)
    p.add_argument("--compare", type=Path)
    p.add_argument("-o", "--output", type=Path, required=True)
    opt = p.parse_args()
    a = json.loads(opt.report.read_bytes())
    answer = audit(a)
    if opt.compare:
        b = json.loads(opt.compare.read_bytes())
        require(a["profile"][2] != b["profile"][2], "expected two different mesh factors")
        overlap(a, b)
        audit(b)
    with opt.output.open("x") as f:
        print(json.dumps(answer, indent=2, allow_nan=False), file=f)
    print("Energy, angular momentum and polarization checks passed. Stored enclosures assumed.")


if __name__ == "__main__":
    main()
