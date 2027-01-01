"""Prove the pure frequency cutoff by neighboring rational witnesses."""

import csv
import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "sample"


def need(condition):
    if not condition:
        raise ValueError("invalid isolation certificate")


def verify(lower, upper, left, right):
    a, b = left
    c, d = right
    need(all(type(v) is int for v in (a, b, c, d)) and b > 0 and d > 0)
    need(b * c - a * d == 1 and Fraction(a, b) < lower <= upper < Fraction(c, d))
    need(lower <= Fraction(a + c, b + d) <= upper)
    return b + d


def shortest(lower, upper):
    """Jump over consecutive mediants on the same side of the interval."""
    need(0 < lower <= upper < 1)
    a, b, c, d = 0, 1, 1, 1
    while True:
        x = Fraction(a + c, b + d)
        if x < lower:
            m, n = lower.numerator, lower.denominator
            k = (m * b - a * n - 1) // (c * n - d * m)
            need(k >= 1)
            a, b = a + k * c, b + k * d
        elif x > upper:
            m, n = upper.numerator, upper.denominator
            k = (c * n - d * m - 1) // (m * b - a * n)
            need(k >= 1)
            c, d = c + k * a, d + k * b
        else:
            left, right = [a, b], [c, d]
            q = verify(lower, upper, left, right)
            return dict(left=left, right=right, first_possible=q)


def certificate(rows):
    cases = []
    for row in rows:
        data = {
            mode: shortest(
                *(Fraction(row[f"frequency_{mode}_{side}"]) for side in ("lo", "hi"))
            )
            for mode in "ABC"
        }
        cases.append(
            dict(
                p=int(row["p"]),
                n=int(row["n"]),
                modes=data,
                through=min(m["first_possible"] for m in data.values()) - 1,
            )
        )
    return dict(
        through=min(t["through"] for t in cases),
        normal_through=min(t["modes"]["C"]["first_possible"] for t in cases) - 1,
        cases=cases,
    )


def check():
    with (DATA / "spectrum.csv").open() as f:
        report = certificate(csv.DictReader(f))
    need(
        len(report["cases"]) == 38
        and report == json.loads((DATA / "isolation.json").read_bytes())
    )
    print("Normal roots of unity excluded through", report["normal_through"])
    print(
        "All single-mode roots of unity excluded through",
        report["through"],
        "on 38 reduced spatial returns.",
    )


if __name__ == "__main__":
    check()
