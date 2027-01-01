"""Directed scalar upper comparison. All bounds are integers in units of S."""

import sys
from math import isqrt, factorial
from functools import lru_cache

S = 10**12


def ceil(x, y):
    assert y > 0
    return -((-x) // y)


def lowroot(x):
    return isqrt(x * S)


def highroot(x):
    return isqrt(x * S) + 1


def invroot(x):
    assert x > 0
    return isqrt(S**3 // x)


def mulup(x, y):
    return ceil(x * y, S)


def prod(*values):
    q = S
    for v in values:
        assert v >= 0
        q = mulup(q, v)
    return q


@lru_cache(None)
def exp_bounds(x):
    assert 0 <= x <= 4 * S
    a = b = S
    for j in range(32, 0, -1):
        a, b = S + x * a // (j * S), S + ceil(x * b, j * S)
    assert 2 * 4**33 * S < factorial(33)
    return a, b + 1


@lru_cache(None)
def geo(s):
    l, r = exp_bounds(s)
    X = (l * l - S * S) * S // (l * l + S * S)
    W = ceil((r * r - S * S) * S, r * r + S * S)
    u = 2 * r * S * S // (r * r + S * S)
    U = ceil(2 * l * S * S, l * l + S * S)
    j = isqrt((S * S + l * l) // 2)
    J = isqrt((S * S + r * r) // 2) + 1
    f0 = j + 2 * invroot(S + ceil(W, 2))
    F0 = J + 2 * (invroot(S + X // 2) + 1)
    return X, W, u, U, j, J, f0, F0


def geometry(s, end):
    X, _, _, U, j, _, f0, _ = geo(s)
    _, W, u, _, _, J, _, F0 = geo(end)
    # d log f_0 / ds
    a = invroot(S + X // 2) + 1
    dlog = ((S + X) * j // S - prod(U, U, a, a, a)) * S // (2 * F0)
    assert dlog > 0

    def bounds(z, no_torque):
        base = S + X // 2
        margin = ceil(z * (isqrt(3 * S * S) + 1), 2 * S)
        l = invroot(base - margin) + 1
        h = invroot(base + margin) + 1
        F = J + l + h
        P = prod(l, l, l) + prod(h, h, h)
        # Upper bound on f_Y at fixed maximum |Y| and minimum base.
        gap = prod(l, l, l) - ((h - 1) ** 3 // (S * S))
        fy = ceil((isqrt(3 * S * S) + 1) * gap, 4 * S)
        fs = (S + X) * j // (2 * S) - ceil(U * U * P, 4 * S * S) - prod(W, z, fy)
        if no_torque:
            D = 0
        elif 2 * z * z <= U * U:
            D = ceil(fy * (isqrt(U * U - z * z) + 1), S)
        else:
            D = ceil(fy * U * U, 2 * S * z)
        return F, fs, D

    c = bounds(U, True)
    y = min(U, ceil(W * S, isqrt(3 * S * S))) if end <= 1316 * S // 1000 else U
    m = bounds(y, False)
    return X, W, U, f0, dlog, c, m


def wall(s):
    # piecewise linear interpolation between these values is used.
    start = 56 * S // 100
    c = 245 * S // 1000
    d = 110 * S // 100
    if s <= start + d:
        return (s - start) * c // d
    return c * exp_bounds((s - start - d) * 95 // 100)[0] // S


def bound(g, B, b, a, A, jump, h, dh):
    X, W, u, f0, dlog, c, m = g
    q = f0 * exp_bounds(h)[0] // (401 * S // 100)
    if q > 10 * S:
        return -100 * S
    best = -100 * S
    for F, fs, D in (c, m):
        if q * 133 > 100 * F:
            continue
        hi = B - a * h // S
        lo = b - mulup(A, h + dh)
        if hi <= 0:
            continue
        if lo <= 0 or fs <= 0:
            return None
        assert hi < S
        wedge = lo * fs - (isqrt(S * S - lo * lo) + 1) * D
        if wedge <= 0:
            return None
        penalty = wedge // (2 * (F - q))
        if penalty <= 0:
            return None
        growth = ceil(hi * W, S) - penalty + ceil(jump * (h + dh), S) - a * dlog // S
        correction = ceil(A * A * u * u, 16 * (S * S - hi * hi) * penalty)
        best = max(best, growth + correction)
    return best


def maximum(g, B, b, a, A, jump, M):
    h = 0
    worst = -100 * S
    pos = 0
    dh = S // M
    for j in range(2 * M):
        v = bound(g, B, b, a, A, jump, h, dh)
        if v is None:
            return 100 * S, h
        if v > worst:
            worst, pos = v, h
        if v == -100 * S:
            _, _, _, f0, _, c, m = g
            q = f0 * exp_bounds(h)[0] // (401 * S // 100)
            assert q > 10 * S or q * 133 > 100 * max(c[0], m[0]) or B - a * h // S <= 0
            break
        h += dh
    else:
        raise ValueError("unbounded radial range")
    return worst, pos


def go(N, M, ell):
    assert 4 * exp_bounds(56 * S // 100)[0] ** 2 > 12 * S * S
    a, b = exp_bounds(1316 * S // 1000)
    assert (b * b - S * S) ** 2 < 12 * S * S * b * b
    assert 365 * exp_bounds(56 * S // 100)[1] < 1000 * S
    assert S % M == 0
    assert N % 100 == 0 and S % N == 0
    b = ceil(ell * S, geo(56 * S // 100)[2]) + 1
    worst = b
    slope = 0
    for i in range(56 * N // 100, 4 * N):
        s = i * S // N
        end = s + S // N
        a, A = wall(s), wall(end)
        jump = (A - a) * N
        assert 0 <= a <= A
        g = geometry(s, end)
        # Proposed rate only. Check it on the whole closed slab.
        for j in range(7):
            B = b + ceil(slope, N)
            if B >= S:
                print("cap", s / S, B / S)
                return False
            v, p = maximum(g, max(B, b), min(B, b), a, A, jump, M)
            if v >= 100 * S:
                print("fail", s / S, b / S, a / S, p / S, g)
                return False
            if slope > v:
                break
            slope = v + 10**6
        else:
            raise ValueError("feedback")
        if i % (N // 5) == 0:
            print("strip", s / S, b / S, a / S, p / S, v / S, flush=True)
        b = B
        worst = max(b, worst)
        slope = v + 10**6
    assert geo(4 * S)[6] > 401 * S // 10
    print("PASS", N, M, "start", ell, "worst", worst)
    return True


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert go(int(sys.argv[1]), int(sys.argv[2]), 365 * S // 1000)
