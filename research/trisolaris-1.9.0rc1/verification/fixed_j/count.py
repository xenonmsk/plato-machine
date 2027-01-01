"""Exact primitive rotation counts by summatory Möbius inversion."""

from functools import lru_cache
from math import gcd


def floor_sum(n, a, b):
    """Sum of floor(a*j/b) over j=1,...,n by Euclidean recursion."""
    if n == 0 or a == 0:
        return 0
    q, a = divmod(a, b)
    result = q * n * (n + 1) // 2
    if not a:
        return result
    # Sum over horizontal slices y=1,...,m, removing floor((yb-1)/a).
    m = n * a // b
    return result + m * n - floor_sum(m, b, a) + m // (a // gcd(a, b))


@lru_cache(None)
def mertens(n):
    if not n:
        return 0
    value = 1
    i = 2
    while i <= n:
        top = n // (n // i)
        value -= (top + 1 - i) * mertens(n // i)
        i = top + 1
    return value


def prefix(n, rho):
    """Number of reduced k/d with 0<k/d<=rho and d<=n."""
    if not 0 <= rho < 1 or type(n) is not int or not 0 <= n <= 100_000_000:
        raise ValueError("rotation outside [0,1) or denominator cap out of range")
    result = 0
    i = 1
    while i <= n:
        top = n // (n // i)
        result += (mertens(top) - mertens(i - 1)) * floor_sum(
            n // i, rho.numerator, rho.denominator
        )
        i = top + 1
    return result
