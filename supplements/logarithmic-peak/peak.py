"""Logarithmic inertia loss with same-step feedback.
Adapted from variable.py in the one-fifth comparison. See Proof.md.
"""

from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError
S = 10**10


def dn(x):
    return x.numerator * S // x.denominator


def up(x):
    return -dn(-x)


def fl(x):
    return Q(isqrt(S * S * x.numerator // x.denominator), S)


def edge(y):
    return fl(1 / (1 - y)) + Q(1, S) + 2 * (fl(3 * (1 + y)) + Q(1, S)) / (1 + 2 * y)


def ir(x):
    return isqrt(S**3 // x)


def f(x):
    return ir(S - x) + 2 * ir(S + (x + 1) // 2)


def hi(x):
    return ir(S - x) + 2 * ir(S + x // 2) + 3


def g(x):
    a = 2 * S + x
    return 2 * ((S + 2 * x) * 2 * ir((a + 1) // 2) - a * (ir(S - x) + 1)) * S // (a * x)


def ceil(a, b):
    return -((-a) // b)


def retained(b2, B2, loss):
    # I >= b^2 * exp(-loss/(S*B2)). Taylor lower polynomial, degree three.
    z = S * B2
    return (
        b2 * (6 * z**3 - 6 * loss * z * z + 3 * loss * loss * z - loss**3) // (6 * z**3)
    )


def test(low, high, cut, n, L, grid=1000):
    b, B, c = low * S // 1000, high * S // 1000, cut * S // 1000
    D = up(edge(Q(cut, 1000)) / L) + 1
    assert c > S // 2 and D < b and S % grid == 0 and S % 1000 == 0
    Y = c
    while f(Y) <= 2 * B:
        Y += S // grid
    assert Y * 1000 <= 948 * S and c * 10 >= 6 * S and B <= 3 * S and D > S
    L0 = dn(L)
    L1 = up(L)
    worst = 0
    worstk = 10**20
    for l in range(c, Y, S // grid):
        h = l + S // grid
        P = loss = Z = 0
        for i in range(1, n + 1):
            a = l - ceil((l - c) * i * i, n * n)
            d = h - ((h - c) * (i - 1) ** 2 // (n * n))
            F = f(a)
            G = g(d)

            def K(r):
                return (
                    2 * L0 * r * r
                    + G * r * S
                    + 6 * r * max(0, F * S - L1 * r)
                    - 4 * (2 * S - L0) * B * B
                ) // (S * S)

            assert 4 * L0 * D + G * S > 0

            def next_step(Kmin):
                assert Kmin > 0
                z = Z + (2 * Kmin * a * (2 * i - 1)) // S
                m = min(Z // ((i - 1) ** 2), z // (i * i)) if i > 1 else z
                assert m > 0
                dt = isqrt((4 * B**4 * (h - c)) // (m * S * S * n * n)) + 1
                rate = max(0, 2 * S - max(L0, F * S // B))
                return z, dt, rate, loss + dt * (2 * P + rate * dt)

            def lower(R):
                kink = min(B, max(R, F * S // L1))
                k = min(K(R), K(kink)) - 1024
                delta = L0 * R - hi(d) * S
                if delta > 0:
                    k += 10 * (S + 2 * d) * R * delta // (d * (2 * S + d) * S)
                return k

            k = lower(D)
            worstk = min(worstk, k)
            tentative = next_step(k)[3]
            R = isqrt(max(D * D, retained(b * b, B * B, tentative)))
            Z, dt, rate, loss = next_step(max(k, lower(R)))
            P += rate * dt
        worst = max(worst, loss)
    result = (retained(b * b, B * B, worst) - D * D) // S
    print(low, high, cut, Y, D, worstk, result, flush=True)
    return result > 0


# These rows use the full 11/50 layer. The two optional first rows
# give a separate radius check for 21/100.
main = [
    (2318, 2320, 630),
    (2320, 2325, 630),
    (2325, 2335, 630),
    (2335, 2350, 640),
    (2350, 2370, 650),
    (2370, 2400, 670),
    (2400, 2450, 680),
    (2450, 2525, 710),
    (2525, 2600, 740),
    (2600, 2700, 760),
    (2700, 2800, 780),
    (2800, 2900, 800),
    (2900, 3000, 820),
]
extra = [(2305, 2310, 625), (2310, 2318, 625)]


def run(rows, lower, power, grid):
    print("L", lower, "steps", power, "grid", grid)
    assert all(x[1] == y[0] for x, y in zip(rows, rows[1:]))
    for b, B, c in rows:
        assert test(b, B, c, power if b < 2330 else power // 2, lower, grid)


if __name__ == "__main__":
    assert (
        extra[0][0] == 2305
        and extra[-1][1] == main[0][0] == 2318
        and main[-1][1] == 3000
    )
    run(main, Q(100, 61), 200, 1000)
    run(extra, Q(200, 121), 200, 1000)
    run(main, Q(100, 61), 240, 2000)
