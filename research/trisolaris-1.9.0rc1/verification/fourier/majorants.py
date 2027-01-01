"""Positive coefficient majorants for the action of a polynomial Fourier predictor."""

from fractions import Fraction as Q
from math import comb

from formal import approximate, require

ORDER = 37


class Power(list):
    """Positive masses by degree, evaluated at the chosen outer radius."""

    def __init__(self, c=0, k=0):
        super().__init__([Q(0)] * (ORDER + 2))
        self[min(k, ORDER + 1)] = Q(c)

    def __add__(self, b):
        if not isinstance(b, Power):
            b = Power(b)
        z = Power()
        for i, (x, y) in enumerate(zip(self, b, strict=True)):
            z[i] = x + y
        return z

    __radd__ = __add__

    def __mul__(self, b):
        if not isinstance(b, Power):
            b = Power(b)
        z = Power()
        for i, x in enumerate(self):
            if x:
                for j, y in enumerate(b):
                    if y:
                        z[min(ORDER + 1, i + j)] += x * y
        return z

    __rmul__ = __mul__

    def tail(self, n):
        return sum(self[n:], Q(0))

    def inv(self):
        require(self[0] == 0 and sum(self) < 1, "series radius")
        z = Power(1)
        for n in range(1, ORDER + 1):
            z[n] = sum(self[j] * z[n - j] for j in range(1, n + 1))
        z[-1] = 1 / (1 - sum(self)) - sum(z)
        require(z[-1] >= 0, "negative tail")
        return z


def envelope(S, t, fmin, fmax, z, select=lambda k, j: True, dx=0):
    """Center the Laurent polynomials in f before taking absolute values."""
    group = {}
    for (k, j, i, b), v in S.items():
        if select(k, j):
            group.setdefault((k, j, b), {})[i] = v
    p = Power()
    m = (fmin + fmax) / 2
    h = (fmax - fmin) / 2
    for (k, j, b), coeff in group.items():
        low = min(coeff)
        c = [Q(0)] * (max(coeff) - low + 1)
        for i, v in coeff.items():
            low_f = i - low
            for r in range(low_f + 1):
                c[r] += v * comb(low_f, r) * m ** (low_f - r)
        norm = sum(abs(v) * h**r for r, v in enumerate(c)) * (fmax if low >= 0 else fmin) ** low
        p[k] += norm * (abs(j) ** dx) * t**k * z**b
    return p


def tails(solution, T, low_f, h, Z, N=22, L=33):
    x, y, action = solution

    def mag(s, *args, **kw):
        return envelope(s, T, low_f, h, Z, *args, **kw)

    X = mag(x - 1)
    Y = mag(y - 1)
    Dx = mag(x - 1, dx=1)
    Dy = mag(y - 1, dx=1)
    DDx = mag(x - 1, dx=2)
    DDy = mag(y - 1, dx=2)
    B = 1 - 2 * ((low_f + h) / 2) ** 3 + h**3
    u = Power(T**3, 3)
    d = Power(T * Z / low_f, 1)
    e = Power(h * T**2, 2)
    J = 1 + u
    # Absolute size of perturbation of each outer argument.
    H = Y + e * (1 + d) * (1 + X) * Q(1, 2)
    G = H.inv()
    A = X.inv()
    Ex = (
        1 + X + J * Dx * 2 + J * J * DDx + A * A + Power(2 * B * T**4 / low_f, 4) * G * G
    ).tail(N + 1)
    Ey = (u * u * (1 + Y) + 2 * u * J * Dy + J * J * DDy + u * u * (1 + d) * G * G).tail(N + 1)
    Em = ((1 + d) * G * G + Y).tail(N + 1)
    vx = 1 + X + J * Dx
    vy = u * (1 + Y) + J * Dy
    raw = (
        (1 + d * d) * (vx * vx * Q(1, 2) + A) + Power(4 * B * T**2 / low_f**2, 2) * (1 + d) * G
    ).tail(L + 1)
    raw += 2 * B / low_f**2 * (vy * vy).tail(L + 5) / T**4
    term = mag(action, lambda k, j: 15 < k <= L and k % 2 == 1)
    return dict(
        X=sum(X),
        Y=sum(Y),
        Ex=Ex,
        Ey=Ey,
        Em=Em,
        raw=raw,
        correction=sum(term),
        odd=[(k, v) for k, v in enumerate(term) if v],
        xe=sum(mag(x - 1, lambda k, j: j % 2 == 0)),
        yw=sum(mag(y - 1, lambda k, j: j != 0)),
    )


if __name__ == "__main__":
    S = approximate()
    for f0, f1, t in [(870, 877, 167), (790, 800, 101), (940, 945, 72), (720, 722, 184)]:
        T = Q(t, 1000)
        low_f, h = Q(f0, 1000), Q(f1, 1000)
        Z = Q(13, 4)
        b = tails(S, T, low_f, h, Z)
        print(t, {k: "%.2g" % float(v) for k, v in b.items() if k != "odd"})
        print(
            [(n, float(2 * v / ((1 - h**3) ** 2 * T**15))) for n, v in b["odd"]],
            float(2 * b["raw"] / ((1 - h**3) ** 2 * T**15)),
        )
