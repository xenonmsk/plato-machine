"""Numerical check of one physical relative recurrence with 12 Cartesian variables."""

import json
import sys
from decimal import Decimal as D
from decimal import localcontext
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "asymmetric"))
from cartesian import step  # noqa:E402


def midpoint(bounds):
    return sum(map(D, bounds)) / 2


def trig(x):
    sine = cosine = D(0)
    term = D(1)
    for j in range(64):
        adjust = term if j % 4 < 2 else -term
        if j % 2:
            sine += adjust
        else:
            cosine += adjust
        term *= x / (j + 1)
    return sine, cosine


def run(row):
    m = Q(row["mass"])
    mu = D(m.numerator) / m.denominator
    masses = [D(1), D(1), mu]
    x = [midpoint(v) for v in row["x"]]
    vy = [midpoint(v) for v in row["vy"]]
    q = [z for a in x for z in (a, D(0))]
    v = [z for a in vy for z in (D(0), a)]
    E = sum(masses[i] * vy[i] ** 2 / 2 for i in range(3)) - sum(
        masses[i] * masses[j] / abs(x[i] - x[j]) for i, j in ((0, 1), (0, 2), (1, 2))
    )
    J = sum(masses[i] * vy[i] * x[i] for i in range(3))
    period = midpoint(row["normalized_unit"])
    for _ in range(48):
        q, v = step(q, v, masses, period / 48)
    angle = (
        -2
        * D("3.141592653589793238462643383279502884197169399375105820974944")
        * midpoint(row["rho"])
    )
    sn, cs = trig(angle)
    target = [z for u in x for z in (u * cs, u * sn)] + [
        z for u in vy for z in (-u * sn, u * cs)
    ]
    gap = max(abs(a - b) for a, b in zip(q + v, target, strict=True))
    return max(gap, abs(J), abs(E + 1))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 80
        data = json.loads((HERE / "results.json").read_bytes())
        err = max(run(row) for row in data["fixed"])
        if err >= D("1e-21"):
            raise ValueError("Cartesian discrepancy")
        print("Eleven numerical rotation checks, maximum absolute discrepancy", err)
