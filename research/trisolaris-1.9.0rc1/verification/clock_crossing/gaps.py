"""Bound exact clock ties in the three fixed-mass root neighbourhoods."""

import json
from fractions import Fraction as Q

from verify import ARCHIVE, REPORT, run


# Keep this directory's verify module separate from the inverse branch verifier.
def separation(row):
    lo, hi = map(Q, row["crossing_ratio_at_center_mass"])
    center = Q(row["q_center"])
    radius = Q(row["ratio_radius"])
    if not center - radius < lo <= hi < center + radius:
        raise ValueError("root not strictly local")
    a, b, c, d = lo // 1, 1, lo // 1 + 1, 1
    while True:
        mid = Q(a + c, b + d)
        if mid < lo:
            n = ((lo.numerator * b - lo.denominator * a) - 1) // (
                lo.denominator * c - lo.numerator * d
            )
            a, b = a + n * c, b + n * d
        elif mid > hi:
            n = ((hi.denominator * c - hi.numerator * d) - 1) // (
                hi.numerator * b - hi.denominator * a
            )
            c, d = c + n * a, d + n * b
        else:
            break
    if not (b * c - a * d == 1 and Q(a, b) < lo <= hi < Q(c, d)):
        raise ValueError("unresolved gap")
    return b + d - 1


def main():
    reports = run(json.loads(ARCHIVE.read_bytes()))
    if reports != json.loads(REPORT.read_bytes())["studies"]:
        raise ValueError("report mismatch")
    for study in reports:
        (row,) = [x for x in study["local"] if x["fixed_parameter"] == "c"]
        a, b = study["inner_masses"]
        if Q(row["c_center"]) != 6 - a - b:
            raise ValueError("outer mass mismatch")
        print(
            (a, b, 6 - a - b),
            "no period tie in local ratio box for exterior turns through",
            separation(row),
        )


if __name__ == "__main__":
    main()
