"""Exact formal series on a ray through the transition, with arbitrary rational mass data."""

from __future__ import annotations

import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
VERIFY = HERE.parents[1] / "verification"
sys.path.insert(0, str(VERIFY / "period_law"))
sys.path.insert(0, str(VERIFY / "asymmetric"))
from orbit import cube  # noqa: E402
from series import require  # noqa: E402


def backend(fast):
    import series

    if not fast:
        return Fraction, series
    import importlib.util

    from flint import fmpq

    spec = importlib.util.spec_from_file_location(
        "rational_series", VERIFY / "period_law/series.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    def exact(a, b=1):
        return fmpq(a) if b == 1 else fmpq(a) / fmpq(b)

    mod.Q = exact
    return exact, mod


def cubic(k, Q):
    """Rational algebra Q[e]/(e³−k). Inversion of arbitrary elements is not needed."""

    class Element:
        __slots__ = ("a", "b", "c")

        def __init__(self, a=0, b=0, c=0):
            self.a, self.b, self.c = Q(a), Q(b), Q(c)

        def __add__(self, t):
            if isinstance(t, Element):
                return Element(self.a + t.a, self.b + t.b, self.c + t.c)
            return Element(self.a + t, self.b, self.c)

        __radd__ = __add__

        def __neg__(self):
            return Element(-self.a, -self.b, -self.c)

        def __sub__(self, t):
            return self + -t

        def __rsub__(self, t):
            return -self + t

        def __mul__(self, t):
            a, b, c = self.a, self.b, self.c
            if isinstance(t, Element):
                x, y, z = t.a, t.b, t.c
                return Element(
                    a * x + k * (b * z + c * y),
                    a * y + b * x + k * c * z,
                    a * z + b * y + c * x,
                )
            return Element(a * t, b * t, c * t)

        __rmul__ = __mul__

        def __truediv__(self, t):
            return self * Q(1, t)

        def __bool__(self):
            return bool(self.a or self.b or self.c)

        def box(self, root):
            def rational(x):
                return Fraction(int(x.numerator), int(x.denominator))

            return root.square() * rational(self.c) + root * rational(self.b) + rational(self.a)

    return Element


def jet(a0, b0, c0, p, n, through=10, fast=False):
    require(through in (10, 12, 14, 16, 18, 20), "requested jet order")
    Q, mod = backend(fast)
    DEG, F, S, constant, solve_inner = mod.DEG, mod.F, mod.S, mod.constant, mod.solve_inner
    residual = 10 + through // 2
    M = a0 + b0
    u = Q(n, p)
    k = u * u * Q(M, M + c0)
    elt = cubic(k, Q)
    ep = elt(0, 1)
    beta = Q(c0, M + c0)
    d0 = Q(a0 - b0, M)
    c = Q(c0, M)
    x = y = constant(1)
    r = constant(u).shift(3)
    al = 1 - r
    d = constant(d0).shift(1)
    a = (1 + d) / 2
    b = (1 - d) / 2
    e = S({(2, 0): ep})

    def mac(x, y):
        return y + (x * e * b).shift(0, 1), y - (x * e * a).shift(0, 1)

    def grad(x, y):
        pos, neg = map(F, mac(x, y))
        s = a * pos + b * neg
        w = x + al * x.derivative()
        E = w + al * w.derivative() - F(x) + c * (e * e * (neg - pos)).shift(0, -1)
        w = r * y + al * y.derivative()
        G = r * w + al * w.derivative() - r * r * s
        return E, G, (s - y).mean()

    def order(E):
        return min((j for j, k in E), default=100)

    token = DEG.set(residual + 2)
    try:
        for _ in range(24):
            E, G, g = grad(x, y)
            if order(E) >= residual and order(G) >= residual and order(g) >= residual - 3:
                break
            x = x - solve_inner(E, 1 / u)
            y = y + g / 3 - S({(j, k): v / (k * k) for (j, k), v in G.items() if k})
        else:
            raise ValueError("formal residual unresolved")
        require(order(x - 1) >= 6 and all(j >= (10 if k else 4) for j, k in y - 1), "branch")
        DEG.set(19 + through)
        pos, neg = mac(x, y)
        inv = (4 * a * b).power(-1) * 4
        L = (x + al * x.derivative()).sq() / 2 + x.sq().power(Q(-1, 2))
        L += beta * inv * (r * y + al * y.derivative()).sq().shift(-4) * (ep / (2 * k))
        L += c * e * inv * (a * pos.sq().power(Q(-1, 2)) + b * neg.sq().power(Q(-1, 2)))
        gap = L.mean() * Q(-2) / (beta**2 * u**5)

        def val(degree):
            return gap.get((degree, 0), elt())

        require(all(not val(j) for j in range(1, 19, 2) if j != 15), "odd degree")
        z = (ep * d0 / u) * (ep * d0 / u)
        c0 = Q(97, 16) - Q(225, 256) * z
        c4 = (171 / beta - 132) / 256 - Q(675, 2048) * z
        c6 = (
            Q(2507, 72)
            - Q(325, 48) * beta
            + z
            * (
                -Q(171, 256) / beta
                + Q(34917, 4096)
                + Q(3615, 1024) * beta
                - Q(18225, 1024) * beta**2
            )
            - Q(2475, 2048) * z * z
        )
        for degree, expected in ((15, c0), (19, ep * ep * c4), (21, u**2 * c6)):
            require(not (val(degree) - expected), "mismatch in earlier law")
        root = cube(Fraction(int(k.numerator), int(k.denominator)))
        return [val(j).box(root) for j in (15, *range(19, 16 + through, 2))]
    finally:
        DEG.reset(token)
