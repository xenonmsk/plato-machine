"""Exact coefficients in t, Fourier index, f and z. Laurent powers of f are allowed."""

from contextvars import ContextVar
from fractions import Fraction as Q
from math import lcm

DEG = ContextVar("max_degree", default=25)


class S(dict):
    def __add__(self, b):
        if not isinstance(b, S):
            b = constant(b)
        z = self.copy()
        for k, v in b.items():
            z[k] = z.get(k, 0) + v
            if not z[k]:
                del z[k]
        return S(z)

    __radd__ = __add__

    def __mul__(self, b):
        if not isinstance(b, S):
            return S({k: v * b for k, v in self.items()}) if b else S()
        if not self or not b:
            return S()
        z = {}
        limit = DEG.get()
        # Convolve integral coefficients under a common exact denominator.
        dl = lcm(*(v.denominator for v in self.values()))
        dr = lcm(*(v.denominator for v in b.values()))
        ordered = sorted(
            (k, j, c, d, v.numerator * (dr // v.denominator)) for (k, j, c, d), v in b.items()
        )
        for (i, j, a, exponent), v in self.items():
            top = limit - i
            if top < ordered[0][0]:
                continue
            x = v.numerator * (dl // v.denominator)
            for k, mode, c, d, y in ordered:
                if k > top:
                    break
                key = i + k, j + mode, a + c, exponent + d
                z[key] = z.get(key, 0) + x * y
        den = dl * dr
        return S({key: Q(v, den) for key, v in z.items() if v})

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return (-self) + b

    def __truediv__(self, b):
        return self * Q(1, b)

    def shift(self, n, j=0):
        return S(
            {
                (k + n, mode + j, a, b): v
                for (k, mode, a, b), v in self.items()
                if k + n <= DEG.get()
            }
        )

    def mean(self):
        return S({(k, mode, a, b): v for (k, mode, a, b), v in self.items() if mode == 0})

    def derivative(self):
        return S({(k, mode, a, b): mode * v for (k, mode, a, b), v in self.items() if mode})

    def conj(self):
        return S({(k, -mode, a, b): v for (k, mode, a, b), v in self.items()})

    def sq(self):
        return self * self.conj()

    def power(self, p):
        z = self - 1
        require(all(k > 0 for k, *_ in z), "non-unit constant term")
        val = constant(1)
        term = val
        n = 1
        while term:
            term = term * z * Q(p - n + 1, n)
            val += term
            n += 1
        return val


def require(cond, message):
    if not cond:
        raise ValueError(message)


def constant(x):
    return S({(0, 0, 0, 0): Q(x)}) if x else S()


def F(x):
    return x * x.sq().power(Q(-3, 2))


def solve_inner(E, sign):
    """Precondition by the inverse limiting blocks and the lifted kernel."""

    z = {}
    for k, j, i, h0 in sorted(set((k, abs(j), f, w) for k, j, f, w in E)):
        if j == 0:
            z[k, 0, i, h0] = E[k, 0, i, h0] / 3
            continue
        a = E.get((k, j, i, h0), 0)
        b = E.get((k, -j, i, h0), 0)
        u = a + b
        v = a - b
        if j == 1:
            # Fourier coefficients of the kernel are (-1/2,3/2).
            # The complement eigenvector (2,1) has eigenvalue five.
            prod = (u - 2 * v) / 2
            z[k - 3, 1, i, h0] = z.get((k - 3, 1, i, h0), 0) + sign * prod / 2
            z[k - 3, -1, i, h0] = z.get((k - 3, -1, i, h0), 0) - 3 * sign * prod / 2
            h = (2 * u + v) / 25
            U, V = 2 * h, h
        else:
            det = j * j * (j * j - 1)
            U = (j * j * u - 2 * j * v) / det
            V = ((j * j + 3) * v - 2 * j * u) / det
        z[k, j, i, h0] = z.get((k, j, i, h0), 0) + (U + V) / 2
        z[k, -j, i, h0] = z.get((k, -j, i, h0), 0) + (U - V) / 2
    return S({k: v for k, v in z.items() if v})


def mon(k=0, i=0, b=0):
    return S({(k, 0, i, b): Q(1)})


r = mon(3)
rot = 1 - r
d = mon(1, -1, 1)
a, b = (1 + d) / 2, (1 - d) / 2
eps = mon(2, 1)
beta = 1 - mon(i=3)


def grad(x, y):
    p = F(y + (x * eps * b).shift(0, 1))
    m = F(y - (x * eps * a).shift(0, 1))
    w = a * p + b * m
    t = x + rot * x.derivative()
    E = t + rot * t.derivative() - F(x) + beta * mon(4, -1) * (m - p).shift(0, -1)
    t = r * y + rot * y.derivative()
    G = r * t + rot * t.derivative() - r * r * w
    return E, G - G.mean(), (w - y).mean()


def energy(x, y, L):
    DEG.set(L + 4)
    t = r * y + rot * y.derivative()
    kinetic = t.sq().mean().shift(-4) * beta * mon(i=-2) * 2
    DEG.set(L)
    p = (y + (x * eps * b).shift(0, 1)).sq().power(Q(-1, 2))
    m = (y - (x * eps * a).shift(0, 1)).sq().power(Q(-1, 2))
    inner = (x + rot * x.derivative()).sq() / 2 + x.sq().power(Q(-1, 2))
    return ((1 - d * d) * inner + kinetic + 4 * beta * mon(2, -2) * (a * p + b * m)).mean()


def approximate(N=22, L=33):
    DEG.set(N)
    x = y = constant(1)
    for i in range(16):
        E, G, w = grad(x, y)
        if not E and not G and not w:
            break
        x = x - solve_inner(E, 1)
        y = (
            y
            + w / 3
            - S({(k, j, z, exponent): v / (j * j) for (k, j, z, exponent), v in G.items()})
        )
    require(not (E or G or w), "stationarity")
    require(min(k for k, *_ in x - 1) >= 6 and min(k for k, *_ in y - 1) >= 4, "order")
    action = energy(x, y, L)
    return x, y, action


if __name__ == "__main__":
    x, y, h = approximate()
    print(len(x), len(y), len(h))
    print([(k, v) for k, v in h.items() if k[0] <= 17 and k[0] % 2])
