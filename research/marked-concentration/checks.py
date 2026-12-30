"""Reproduce the numerical table and finite checks in Concentration.tex.

Run with Python 3.9 or later and assertions enabled. Only the standard
library is used. This file does not prove the asymptotic estimates.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, gcd, isqrt, prod

if not __debug__:
    raise RuntimeError("Checks need assertions enabled")


def log_bounds(t):
    """Positive logarithms by the odd-power expansion, with rational error."""
    assert Q(1) <= t <= Q(4)
    u = (t - 1) / (t + 1)
    lower = sum(2 * u**j / j for j in range(1, 60, 2))
    return lower, lower + 2 * u**61 / (61 * (1 - u*u))


def rates():
    rows = [
        (".692", ".5001", ".50001", ".5", ".4998"),
        ("1.370", ".9899", ".98981", ".9898", ".01"),
        ("1.385", ".999", ".99891", ".9989", ".0009"),
    ]
    l, u = log_bounds(Q(2))
    print("b rho printed_bound a z | floor(10^10 F)")
    for row in rows:
        b, r, bound, a, z = map(Q, row)
        k0, k1 = b / u, b / l
        assert Q(1, 2) <= b < 4 and Q(1, 2) < r < 1 and k0 > r
        lower = b - k1 * log_bounds(k1/r)[1] + k1 - r
        upper = b - k0 * log_bounds(k0/r)[0] + k0 - r
        assert 0 < a < bound < lower and 0 < z < min(bound, 1-r)
        floor = int(lower * 10**10)
        assert floor == int(upper * 10**10)
        print(*row, "|", floor)
    assert Q(".9") * l > Q(".5") and Q(9, 8) * Q("1.1") * u < Q(".9")
    assert Q("1.416")**2 > 2 and Q("2.52")**3 > 16
    assert Q(".25") + (Q("1.416")-1)/2 == Q(".458")
    assert -Q(".3") + (Q("2.52")-1)/2 == Q(".46")
    assert Q(".842") > u and 2**500 * 921**921 < 1342**921
    print("Capacity range, exterior tilts, single-subset ceiling verified")


def damping():
    cases = 0
    for n, m, step in product(range(19), range(2, 22, 2), range(11)):
        x = Q(step, 10)
        poly = sum((-x)**j * comb(n, j) for j in range(m+1))
        assert 0 <= poly - (1-x)**n <= x**m * comb(n, m)
        cases += 1
    print("Damped polynomial checks", cases)


def subsets(items):
    for k in range(len(items)+1):
        yield from combinations(items, k)


def signed_marks():
    # The two labels 2 and 7 coincide at p=5. Symbol 0 stands for
    # inactivity at that column. Every coincident label is recorded.
    primes = (5, 11, 13)
    labels = (2, 7)
    alphabet = [sorted({0, *(h % p for h in labels)}) for p in primes]
    cases = negatives = 0
    for word in product(*alphabet):
        active = [i for i, symbol in enumerate(word) if symbol]

        def value(chosen):
            c = [sum(word[i] == h % primes[i] for i in chosen) for h in labels]
            return Q(c[0] - 2*c[1], 6) if c[0] <= 1 else Q(1)

        terms = {}
        for used in subsets(active):
            r = len(used)
            coeff = sum((-1)**(r-len(sub)) * value(sub) for sub in subsets(used))
            assert abs(coeff) <= 2**r
            terms[used] = coeff
        assert sum(terms.values()) == value(active)
        for cut in range(1, 5):
            v = sum(c for used, c in terms.items() if len(used) < cut)
            err = (1 + 3**cut) * comb(len(active), cut)
            assert v-err <= value(active) <= v+err
            negatives += v < 0
            cases += 1
    assert negatives > 0
    print("Signed marked checks", cases, "negative truncations", negatives)


def tau(n):
    return 2 * sum(n % k == 0 for k in range(1, isqrt(n)+1)) - (isqrt(n)**2 == n)


def protected_factor():
    # Explicit small-scale test with h not dividing the progression step.
    Q0 = 2**4 * 3**2
    primes = (5, 7, 11, 13, 17, 19)
    tested = detected = 0
    for j, h in product(range(1, 181), range(5, 41)):
        if Q0 % h == 0:
            continue
        n = Q0*j
        g = gcd(Q0, h)
        support = [p for p in primes if (n-h) % p == 0]
        assert (n-h) % (g*prod(support)) == 0
        bound = tau(g) * 2**len(support)
        assert tau(n-h) >= bound
        detected += bound > h+2
        tested += 1
    assert detected > 0
    print("Protected-factor checks", tested, "detections", detected)


if __name__ == "__main__":
    rates()
    damping()
    signed_marks()
    protected_factor()
