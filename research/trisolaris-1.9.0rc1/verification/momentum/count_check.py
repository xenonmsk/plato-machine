"""Cross-check the census without the Möbius function or the Euclidean floor algorithm."""

from functools import lru_cache
from math import isqrt

from census import Q, census, fixed, ranks, require


def triangle(n, a, b):
    # Count lattice points on each horizontal row. For coprime a,b the
    # number of rows with integral intercept equals floor(n/b).
    if not a or not n:
        return 0
    if a >= b:
        return (a // b) * n * (n + 1) // 2 + triangle(n, a % b, b)
    m = n * a // b
    return n * m - triangle(m, b, a) + n // b


def alternative(p, x, y):
    def endpoint(z):
        left, right = fixed.neighbors(z)
        require(left.denominator + right.denominator > p, "endpoint unresolved")
        return left.numerator, left.denominator

    a, b = endpoint(x)
    c, d = endpoint(y)

    @lru_cache(None)
    def count(n):
        if n * c < d:
            return 0
        # Remove the copies of every primitive lattice point scaled by j>=2.
        total = triangle(n, c, d) - triangle(n, a, b)
        h = isqrt(n)
        for j in range(2, h + 1):
            total -= count(n // j)
        for q in range(1, n // (h + 1) + 1):
            total -= (n // q - n // (q + 1)) * count(q)
        return total

    return count(p)


if __name__ == "__main__":
    s = ranks()
    for p in (100, 10**4, 10**6, 10**9):
        a, b = Q(1, 10), Q(1, 8)
        exact = alternative(p, s[a], s[b])
        require(exact == census(a, b, p, s), "two counts disagree")
        print(p, exact)
