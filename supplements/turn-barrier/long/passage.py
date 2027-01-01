"""Lower angular sums adapted from the meridional comparison.
Directed analytic exclusions for the long isosceles passage.
All decisions use integers, with a checked integer cube root.
Parameters are strip width in millionths and the denominator of the v step.
"""

import sys
from math import isqrt

if not __debug__:
    raise RuntimeError("Assertions required")
S = 10**12


def floor_cbrt(x):
    assert x > 0
    z = int(x ** (1 / 3))
    if z**3 > x:
        z -= 1
    if (z + 1) ** 3 <= x:
        z += 1
    assert z**3 <= x < (z + 1) ** 3
    return z


def powlo(a):
    # a is a lower bound for A=F(s)/F_cut(t), times S, clipped at 1.
    # A^gamma >= A^(2/3) (1-.001(A-1)), increasing minorant on [1,100].
    a = max(a, S)
    assert a <= 100 * S
    return floor_cbrt(a * a * S) * (1001 * S - a) // (1000 * S)


assert 401 * 3000 > 602 * (2000 - 3)


def Fbounds(t):
    # F= sqrt((1+t^2)/2) * [1/t + 4 sqrt(3)/(3-t^2)]
    p = isqrt((S * S + t * t) // 2)
    rt = isqrt(3 * S * S)
    d = 3 * S * S - t * t
    assert d > 0
    lo = S * S // t + 4 * rt * S * S // d
    hi = S * S // t + 1 + 4 * (rt + 1) * S * S // d + 1
    return p * lo // S, (p + 1) * hi // S + 1


def Fcut_hi(t):
    if 3 * t * t >= S * S:
        return isqrt(25 * S * S // 2) + 1
    return Fbounds(t)[1]


def compare(a, b, step):
    # s in [a,b]/S, v grid denominator step. t=s(1+v^2).
    # All endpoint arguments in Fcut_hi below are rounded DOWN.
    fc = Fbounds(b)[0]
    sa = 2 * a * S * S // (S * S + a * a)
    ell = sa * powlo(fc * S // Fcut_hi(S)) // S
    m = min(2 * ell, ell + 365 * S // 1000)
    if m > S:
        return None
    r = isqrt(S * S - m * m) + 1
    assert r < S
    t0 = isqrt(S * S * (2 * S - r) // (2 * S + r))
    # theta0 >= pi/2 - asin(sqrt(3)*r/sqrt(4-r^2))
    t = isqrt(3 * r * r * S * S // (4 * S * S - r * r)) + 1
    assert 0 < t < S
    from math import comb

    u = sum(
        (comb(2 * j, j) * t ** (2 * j + 1)) // ((2 * j + 1) * 4**j * S ** (2 * j)) + 1
        for j in range(16)
    )
    u += t**33 // (S**30 * (S * S - t * t)) + 1
    angle = 1570796326794 - u
    d = step**2
    j = 0
    while b * (d + (j + 1) ** 2) <= d * t0:
        l = d + j * j
        h = d + (j + 1) ** 2
        # lower sin(c)/sin(beta) at s=a/S, z=h/d
        g = S * (d * d * S * S + a * a * h * h) // (d * h * (S * S + a * a))
        # lower (F(s)/F_cut(t))^gamma at s=b/S, z=l/d
        A = fc * S // Fcut_hi(b * l // d)
        k = g * powlo(A) // S
        if k >= S:
            return None
        angle += (h - l) * k * S // (h * (isqrt(S * S - k * k) + 1))
        j += 1
    return angle


def run(delta, step):
    # D<10, x_min>=1/(4.01*10)^2 implies s>0.015. sin(beta_turn)<=.64, s<.37.
    from fractions import Fraction as Q

    lo5 = sum(Q((-1) ** i, (2 * i + 1) * 5 ** (2 * i + 1)) for i in range(12))
    h239 = sum(Q((-1) ** i, (2 * i + 1) * 239 ** (2 * i + 1)) for i in range(3))
    assert 8 * lo5 - 2 * h239 > Q(1570796326794, S)
    assert 2 * 401**2 * 100 * 15**2 < 100**2 * 1000**2
    assert 2 * 370 * 1000 * 100 > 64 * (1000**2 + 370**2)
    assert Fbounds(15 * S // 1000)[1] < 300 * S
    lo, hi = 15 * S // 1000, 370 * S // 1000
    pending = [(lo, hi)]
    total = 0
    worst = 10 * S
    where = None
    while pending:
        a, b = pending.pop()
        q = compare(a, b, step)
        if q is not None and 7 * q <= 22 * S:
            assert b - a > delta * S // 10**6, (a, b, q / S)
            m = (a + b) // 2
            pending.extend([(a, m), (m, b)])
            continue
        total += 1
        if q is not None and q < worst:
            worst = q
            where = (a, b)
    print("PASS", delta, step, total, "lower x 1e12", worst, "at", where)


if __name__ == "__main__":
    run(*(map(int, sys.argv[1:]) if len(sys.argv) > 1 else (1, 800)))
