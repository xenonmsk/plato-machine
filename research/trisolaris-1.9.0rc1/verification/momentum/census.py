"""Exact finite census of distinct third masses on the zero-momentum branch."""

import argparse
import json
import sys
from functools import lru_cache

from monotone import HERE, Q, audit, require

sys.path.insert(0, str(HERE.parent / "fixed_j"))
import verify as fixed  # noqa: E402


def ranks():
    data = json.loads((HERE.parent / "fixed_j/receipts.json").read_bytes())
    out = {}
    for text in data:
        parts = text.splitlines()[0].split()
        if parts[2] != "point":
            continue
        m = Q(int(parts[3]), int(parts[4]))
        key = fixed.point_key(m)
        result, rotation = fixed.slope(key, text)
        if result["covered_by_hierarchy"]:
            out[m] = rotation / (1 - rotation)
    return out


def sum_floor(a, b, p):
    """Sum floor(a*i/b) for i=1..p. Euclidean reduction of the lattice triangle."""
    n = p + 1
    c = 0
    acc = 0
    while True:
        whole, a = divmod(a, b)
        offset, c = divmod(c, b)
        acc += n * (n - 1) // 2 * whole + n * offset
        n, c = divmod(a * n + c, b)
        if not n:
            return acc
        a, b = b, a


def mertens_counts(p):
    # Sieve prefix and quotient recurrence for sum_{j<=n} mu(j).
    h = min(1_000_000, p)
    mu = [1] * (h + 1)
    mu[0] = 0
    composite = bytearray(h + 1)
    for j in range(2, h + 1):
        if composite[j]:
            continue
        for k in range(j, h + 1, j):
            mu[k] = -mu[k]
            composite[k] = 1
        for k in range(j * j, h + 1, j * j):
            mu[k] = 0
    for j in range(1, h + 1):
        mu[j] += mu[j - 1]

    @lru_cache(None)
    def M(n):
        if n <= h:
            return mu[n]
        t = 1
        i = 2
        while i <= n:
            m = n // i
            j = n // m
            t -= (j - i + 1) * M(m)
            i = j + 1
        return t

    j = 0
    while j < p:
        m = p // (j + 1)
        k = p // m
        weight = M(k) - M(j)
        if weight:
            yield m, weight
        j = k


def cut(span, p):
    # Any internal rational separator has the same floors for p below the gap.
    a, b = fixed.neighbors(span)
    require(
        a < span.lo <= span.hi < b
        and b.numerator * a.denominator - a.numerator * b.denominator == 1,
        "gap",
    )
    require(p < a.denominator + b.denominator, "boundary not separated")
    return a.numerator + b.numerator, a.denominator + b.denominator


def census(lo, hi, p, src):
    require(type(p) is int and 1 <= p <= 10**9, "inner turn cap must be in 1..10^9")
    require(lo in src and hi in src and lo < hi, "select ordered, certified mass endpoints")
    x, y = src[lo], src[hi]
    require(0 < x.lo and x.hi < y.lo and y.hi <= Q(1, 48), "different branch")
    a, b = cut(x, p)
    c, d = cut(y, p)
    count = sum(w * (sum_floor(c, d, m) - sum_floor(a, b, m)) for m, w in mertens_counts(p))
    require(count >= 0, "count")
    return count


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mass", nargs=2, type=Q, default=(Q(1, 10), Q(1, 8)))
    p.add_argument("--pmax", type=int, default=10**6)
    args = p.parse_args()
    audit()
    s = ranks()
    print("Stored interval enclosures assumed. Available fixed-mass endpoints:", *sorted(s))
    print(*args.mass, args.pmax, census(*args.mass, args.pmax, s))
