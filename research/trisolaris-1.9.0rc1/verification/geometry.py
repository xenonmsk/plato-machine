"""Integer interval geometry of the two brakes."""

from itertools import combinations
from math import isqrt

S = 1 << 197


def require(ok, why):
    if not ok:
        raise ValueError(why)


def ceiling(a, b):
    require(b > 0, "Nonpositive divisor")
    return -(-a // b)


class Interval:
    """Separate integer implementation of the reversible-map inclusion test."""

    def __init__(self, lo, hi=None):
        self.l, self.h = lo, lo if hi is None else hi
        require(self.l <= self.h, "reversed interval")

    def __neg__(self):
        return Interval(-self.h, -self.l)

    def __add__(self, other):
        return Interval(self.l + other.l, self.h + other.h)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if isinstance(other, int):
            return Interval(
                min(other * self.l, other * self.h), max(other * self.l, other * self.h)
            )
        products = [x * y for x in (self.l, self.h) for y in (other.l, other.h)]
        return Interval(min(products) // S, ceiling(max(products), S))

    def inv(self):
        require(self.l > 0, "interval inversion")
        return Interval(S * S // self.h, ceiling(S * S, self.l))

    def root(self):
        require(self.l > 0, "interval square root")
        return Interval(isqrt(self.l * S), isqrt(self.h * S) + 1)


def reversal(root, rho, radius):
    """The uniqueness box must contain the entire image of the posterior box."""
    worst = 0
    for center, target in zip(root["X"], reversed(root["X"])):
        a, b, u, v, t0, t1 = [Interval(p - rho, p + rho) for p in center]
        left = -a * 2 - b
        right = a + b * 2
        w = (left * v) * right.inv()
        potential = (b - a).inv() + left.inv() + right.inv()
        rad = (potential + Interval(root["E"])) * 4 - (u * u) * 3 - (v * v + w * v + w * w) * 4
        x = (rad.root() - u) * Interval(S // 2)
        require((u * 2 + x).l > 0, "reversal Euler branch")
        for image, p in zip([-b, -a, x, w, t1, t0], target):
            worst = max(worst, p - image.l, image.h - p)
    require(worst < radius, "reversal image outside uniqueness box")
    return worst


def shape(row, point, radius, sign, bits):
    """Recover a canonical triangle, including the original label order."""
    h = 1 << bits
    chart = []
    for j in (0, 1):
        offset = 20 + 12 * j
        lip = sum(abs(row[t]) + row[t + 1] for t in range(offset, offset + 10, 2))
        chart.extend([sign * point[4 * j], point[4 * j + 1] + ceiling(lip * radius, S)])
    x, rx, y, ry = chart

    def length(dx):
        u, v = abs(dx + x), abs(y)
        return isqrt(max(0, u - rx) ** 2 + max(0, v - ry) ** 2), isqrt(
            (u + rx) ** 2 + (v + ry) ** 2
        ) + 1

    lengths = [length(-h // 2), length(h // 2), (h, h)]
    order = sorted(range(3), key=lambda j: lengths[j][0])
    (a, A), (b, B), (c, C) = [lengths[j] for j in order]
    require(0 < a <= A < b <= B < c <= C and abs(y) > ry, "Indeterminate orientation")
    odd = sum(order[i] > order[j] for i, j in combinations(range(3), 2)) % 2
    sides = [[a * h // C, ceiling(A * h, c)], [b * h // C, ceiling(B * h, c)]]
    return sides, [i + 1 for i in order], (y < 0) != bool(odd)
