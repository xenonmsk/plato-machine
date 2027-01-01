"""Enclose the unique crossing and test the order at a supplied outer mass."""

import argparse
import hashlib
import json
import math
from fractions import Fraction as Q
from pathlib import Path

from bounds import require

HERE = Path(__file__).resolve().parent
EXPECTED = "173003d8c833ed0c8e42b209c8e3b224a68164d7ab20927402cbb08c1ded48b4"
SOURCE = "987f23ec60f09070301581121c3e5e6ee49b8d3740b4978fdf4ed452fe967447"


def pinned(path, digest):
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == digest, "changed enclosure file")
    return json.loads(data)


def outward(lo, hi):
    require(lo <= hi, "inconsistent brackets")

    def fmt(n):
        i, j = divmod(n, 10**36)
        return f"{i}.{j:036d}"

    return [fmt(math.floor(lo * 10**36)), fmt(math.ceil(hi * 10**36))]


def query(a, b, p, n, mass=None, full=False):
    require(
        all(type(v) is int and v > 0 for v in [a, b, p, n]) and math.gcd(p, n) == 1,
        "positive masses and coprime turns required",
    )
    require(
        mass is None or type(mass) in (int, Q) and mass > 0, "positive rational mass required"
    )
    q = Q(p, n)
    report = pinned(HERE / "sample/report.json", EXPECTED)
    studies = pinned(HERE.parent / "clock_crossing/results.json", SOURCE)["studies"]
    if full:
        from connect import replay

        require(report == replay(), "fresh arithmetic mismatch")
    result = dict(
        energy=-1,
        inner=[a, b],
        turns=[p, n],
        basis="Replayed Fourier bounds on stored flow"
        if full
        else "Stored Fourier and flow enclosures",
        scope="Selected two reflected branches",
        status="unresolved outside rectangles",
    )
    for curve, study in zip(report["curves"], studies, strict=True):
        q0, q1 = curve["ratio"]
        if [a, b] != curve["inner"] or not q0 <= q <= q1:
            continue
        cl, ch = map(Q, study["third_mass"])
        E = Q(curve["derivative_error_upper"], report["scale"])
        A = Q(curve["log_derivative_margin_lower"], report["scale"]) + E
        # The actual leading derivative magnitude is common to both directions.
        lower = (a + b + cl) / q1 * (A - E) / (A + E)
        upper = (a + b + ch) / q0 * (A + E) / (A - E)
        require(0 < lower <= upper, "slope")
        lo, hi = cl, ch
        for x in study["local"]:
            if x["fixed_parameter"] == "q":
                ql = qh = Q(x["q_center"])
                ml, mh = map(Q, x["crossing_mass_at_center_ratio"])
            else:
                ql, qh = map(Q, x["crossing_ratio_at_center_mass"])
                ml = mh = Q(x["c_center"])
            lo = max(lo, ml + min(lower * (q - qh), upper * (q - qh)))
            hi = min(hi, mh + max(lower * (q - ql), upper * (q - ql)))
        result.update(
            status="unique crossing mass",
            crossing=outward(lo, hi),
            dc_dq=outward(lower, upper),
            mass_domain=study["third_mass"],
        )
        if mass is not None:
            status = "unresolved inside bracket"
            if not cl <= mass <= ch:
                status = "unresolved outside rectangle"
            elif mass < lo:
                status = "retrograde shorter"
            elif mass > hi:
                status = "retrograde longer"
            result.update(mass=str(mass), order=status)
        break
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for field in ("a", "b", "p", "n"):
        ap.add_argument(field, type=int)
    ap.add_argument("--mass", type=Q, help="exact third mass for a sign test")
    ap.add_argument(
        "--replay",
        action="store_true",
        help="recompute the symbolic and rational bounds on stored flow enclosures",
    )
    args = ap.parse_args()
    print(json.dumps(query(args.a, args.b, args.p, args.n, args.mass, args.replay), indent=2))
