"""Elementary rational intervals, matrix operations and outward square roots."""
from __future__ import annotations

from fractions import Fraction as Q
from math import isqrt


def require(ok, why):
    if not ok:
        raise ValueError(why)


class Interval:
    __slots__ = ("lo", "hi")

    def __init__(self, a, b=None):
        self.lo = Q(a)
        self.hi = self.lo if b is None else Q(b)
        require(self.lo <= self.hi, "Reversed interval")

    def __repr__(self):
        return f"[{self.lo},{self.hi}]"

    def endpoints(self):
        return [str(self.lo), str(self.hi)]

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, b):
        if isinstance(b, Interval):
            return Interval(self.lo + b.lo, self.hi + b.hi)
        return Interval(self.lo + b, self.hi + b)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if isinstance(b, Interval):
            x = (self.lo * b.lo, self.lo * b.hi, self.hi * b.lo, self.hi * b.hi)
        else:
            x = (self.lo * b, self.hi * b)
        return Interval(min(x), max(x))

    __rmul__ = __mul__

    def inverse(self):
        require(self.lo > 0 or self.hi < 0, "Division through zero")
        return Interval(1 / self.hi, 1 / self.lo)

    def __truediv__(self, b):
        return self * b.inverse() if isinstance(b, Interval) else self * (1 / Q(b))

    def overlaps(self, b):
        return max(self.lo, b.lo) <= min(self.hi, b.hi)

    def contains(self, val):
        return self.lo <= val <= self.hi

    def abs_upper(self):
        return max(self.hi, -self.lo)

    def abs_lower(self):
        return max(Q(0), self.lo, -self.hi)

    def square(self):
        return Interval(self.abs_lower() ** 2, self.abs_upper() ** 2)

    def sqrt(self):
        require(self.lo >= 0, "Square root through zero")
        scale = 1 << 640

        def lower(t):
            return isqrt(t.numerator * scale**2 // t.denominator)

        left = lower(self.lo)
        u = lower(self.hi)
        right = u if u * u * self.hi.denominator == self.hi.numerator * scale**2 else u + 1
        return Interval(Q(left, scale), Q(right, scale))


def multiply(a, b):
    cols = list(zip(*b, strict=True))
    return [
        [sum((x * y for x, y in zip(row, col, strict=True)), start=Interval(0)) for col in cols]
        for row in a
    ]


def norm(a):
    return max(sum(v.abs_upper() for v in row) for row in a)
