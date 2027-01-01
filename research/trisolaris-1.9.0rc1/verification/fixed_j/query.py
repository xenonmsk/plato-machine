"""Invert a closed mass interval for labelled winding targets at J=0."""

import argparse
import json
import math
from fractions import Fraction as Q

from count import prefix
from verify import (
    HERE,
    LIMIT,
    Box,
    certify,
    keys,
    minimum,
    neighbors,
    point_key,
    require,
    run,
    slope,
)


def classify(lo, hi, p, n):
    require(p > 0 and math.gcd(p, n) == 1, "use coprime (p,n), p positive")
    if n >= 0:
        return "excluded"
    rho = Q(-n, p - n)
    if rho < lo.lo or rho > hi.hi:
        return "excluded"
    if lo.hi < rho < hi.lo:
        return "unique interior mass"
    return "unresolved"


def population(lo, hi, cap):
    lower = max(0, prefix(cap, hi.lo) - prefix(cap, lo.hi))
    upper = prefix(cap, hi.hi) - prefix(cap, lo.lo)
    # The two interval endpoints are rational outward bounds. A possible
    # numerator exactly on the lower bound must be retained.
    if lo.lo > 0 and lo.lo.denominator <= cap:
        upper += 1
    return lower, upper


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("low", type=Q)
    ap.add_argument("high", type=Q)
    ap.add_argument("--target", nargs=2, type=int, metavar=("P", "N"))
    ap.add_argument(
        "--through", type=int, default=10000, help="maximum relative winding p-n, at most 10^8"
    )
    args = ap.parse_args()
    require(0 < args.low <= args.high <= LIMIT, "positive masses up to 13/80")
    cases = json.loads((HERE / "receipts.json").read_bytes())
    require(
        certify(cases) == json.loads((HERE / "results.json").read_bytes()), "altered branch"
    )
    known = dict(zip(keys(), cases, strict=True))
    new = []

    def endpoint(m):
        key = point_key(m)
        if key not in known:
            known[key] = run(key)
            new.append(known[key])
        return slope(key, known[key])[1]

    lo, hi = map(endpoint, (args.low, args.high))
    result = dict(
        masses=[str(args.low), str(args.high)],
        scope="selected perpendicular-return family with stored branch enclosures",
        relative_cap=args.through,
        primitive_count_bounds=population(lo, hi, args.through),
        new_receipts=new,
    )
    a, b = neighbors(Box(lo.lo, hi.hi))
    rho = Q(a.numerator + b.numerator, minimum(a, b))
    result["excluded_relative_winding_through"] = rho.denominator - 1
    if lo.hi < rho < hi.lo:
        p = rho.denominator - rho.numerator
        result["minimum_relative_winding_witness"] = [p, -rho.numerator, -rho.numerator]
    if args.target:
        result["target"] = args.target
        result["decision"] = classify(lo, hi, *args.target)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
