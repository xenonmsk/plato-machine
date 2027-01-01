"""Exact finite-order nonresonance tests on outward decimal frequency boxes."""

from fractions import Fraction
from math import ceil, floor

SCALE = 10**26


def decimal_box(x):
    def endpoint(b):
        m, e = b.man_exp()
        return int(m) * Fraction(2) ** int(e) * SCALE

    return floor(endpoint(x.lower())), ceil(endpoint(x.upper()))


def scan(angles, order=64):
    """Scan one representative of each opposite pair of nonzero triples."""
    if not (type(order) is int and 1 <= order <= 128 and len(angles) == 3):
        raise ValueError("bad finite scan")

    def multiples(x):
        low, high = decimal_box(x)
        return {
            i: (i * low, i * high) if i >= 0 else (i * high, i * low)
            for i in range(-order, order + 1)
        }

    a, b, c = map(multiples, angles)
    gap = SCALE
    near = None
    tested = 0
    for i in range(order + 1):
        left, h = a[i]
        r = order - i
        for j in range(-r if i else 0, r + 1):
            u, v = b[j]
            lo, hi = left + u, h + v
            d = r - abs(j)
            for k in range(-d if i or j else 1, d + 1):
                x, y = c[k]
                p = lo + x
                q = hi + y
                distance = min(p % SCALE, SCALE - (p % SCALE + q - p))
                if distance < gap:
                    gap = max(0, distance)
                    near = [i, j, k]
                tested += 1
    if tested != order * (2 * order**2 + 3 * order + 4) // 3:
        raise ValueError("incomplete resonance enumeration")
    return dict(order=order, triples=tested, gap_lower=gap, scale=SCALE, limiting_triple=near)
