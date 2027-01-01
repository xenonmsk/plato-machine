"""Sparse formal series in t and exp(i theta), on the real reflection subspace."""

from contextvars import ContextVar
from fractions import Fraction as Q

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
        z = {}
        limit = DEG.get()
        for (i, j), v in self.items():
            for (k, mode), w in b.items():
                if i + k <= limit:
                    key = i + k, j + mode
                    z[key] = z.get(key, 0) + v * w
                    if not z[key]:
                        del z[key]
        return S(z)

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
        return S({(k + n, mode + j): v for (k, mode), v in self.items() if k + n <= DEG.get()})

    def mean(self):
        return S({(k, mode): v for (k, mode), v in self.items() if mode == 0})

    def derivative(self):
        return S({(k, mode): mode * v for (k, mode), v in self.items() if mode})

    def conj(self):
        return S({(k, -mode): v for (k, mode), v in self.items()})

    def sq(self):
        return self * self.conj()

    def power(self, p):
        z = self - 1
        require(all(k > 0 for k, _ in z), "non-unit constant term")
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
    return S({(0, 0): Q(x)}) if x else S()


def F(x):
    return x * x.sq().power(Q(-3, 2))


def solve_inner(E, sign):
    """Precondition by the inverse limiting blocks and the lifted kernel."""

    z = {}
    for k, j in sorted(set((k, abs(j)) for k, j in E)):
        if j == 0:
            z[k, 0] = E[k, 0] / 3
            continue
        a = E.get((k, j), 0)
        b = E.get((k, -j), 0)
        u = a + b
        v = a - b
        if j == 1:
            # Fourier coefficients of the kernel are (-1/2,3/2).
            # The complement eigenvector (2,1) has eigenvalue five.
            prod = (u - 2 * v) / 2
            z[k - 3, 1] = z.get((k - 3, 1), 0) + sign * prod / 2
            z[k - 3, -1] = z.get((k - 3, -1), 0) - 3 * sign * prod / 2
            h = (2 * u + v) / 25
            U, V = 2 * h, h
        else:
            det = j * j * (j * j - 1)
            U = (j * j * u - 2 * j * v) / det
            V = ((j * j + 3) * v - 2 * j * u) / det
        z[k, j] = z.get((k, j), 0) + (U + V) / 2
        z[k, -j] = z.get((k, -j), 0) + (U - V) / 2
    return S({k: v for k, v in z.items() if v})


def run(f, z, sgn):
    """Compute a rational action jet for inner total mass one and d=t*z/f."""
    require(
        isinstance(f, Q) and 0 < f < 1 and type(z) in (Q, int) and sgn in (-1, 1),
        "invalid interpolation point",
    )
    token = DEG.set(14)
    try:
        return compute(f, z, sgn)
    finally:
        DEG.reset(token)


def compute(f, z, sgn):
    g = 1 - f**3
    c = g / f**3
    x = y = constant(1)
    r = constant(sgn).shift(3)
    al = 1 - r
    d = constant(z / f).shift(1)
    a = (1 + d) / 2
    b = (1 - d) / 2
    e = constant(f).shift(2)

    def mac(x, y):
        return y + (x * e * b).shift(0, 1), y - (x * e * a).shift(0, 1)

    def grad(x, y):
        p, m = map(F, mac(x, y))
        fsum = a * p + b * m
        w = x + al * x.derivative()
        E = w + al * w.derivative() - F(x) + c * (e * e * (m - p)).shift(0, -1)
        w = r * y + al * y.derivative()
        G = r * w + al * w.derivative() - r * r * fsum
        return E, G, (fsum - y).mean()

    # Only residual orders matter. The iteration is a way to find a candidate.
    for _ in range(10):
        E, G, g0 = grad(x, y)
        if (
            min((j for j, k in E), default=100) > 12
            and min((j for j, k in G), default=100) > 12
            and min((j for j, k in g0), default=100) > 9
        ):
            break
        x = x - solve_inner(E, sgn)
        y = y + g0 / 3 - S({(j, k): v / (k * k) for (j, k), v in G.items() if k})
    E, G, g0 = grad(x, y)
    require(
        all(j >= 13 for j, _ in E)
        and all(j >= 13 for j, _ in G)
        and all(j >= 10 for j, _ in g0),
        "residual degree",
    )
    require(
        all(j >= 6 for j, _ in x - 1) and all(j >= 4 if k == 0 else j >= 10 for j, k in y - 1),
        "wrong small branch",
    )
    DEG.set(25)
    p, m = mac(x, y)
    reciprocal = (4 * a * b).power(-1) * 4
    L = (x + al * x.derivative()).sq() / 2 + x.sq().power(Q(-1, 2))
    L += g * reciprocal * (r * y + al * y.derivative()).sq().shift(-4) / (2 * f * f)
    L += c * e * reciprocal * (a * p.sq().power(Q(-1, 2)) + b * m.sq().power(Q(-1, 2)))
    require(all(isinstance(v, Q) for v in L.values()), "non-rational coefficient")
    return L.mean()


def coefficients(beta, z2):
    """Power coefficients 15, 19 (divided by f²) and 21 of the scaled action gap."""
    return (
        Q(97, 16) - Q(225, 256) * z2,
        (171 / beta - 132) / 256 - Q(675, 2048) * z2,
        Q(2507, 72)
        - Q(325, 48) * beta
        + z2
        * (
            -Q(171, 256) / beta
            + Q(34917, 4096)
            + Q(3615, 1024) * beta
            - Q(18225, 1024) * beta**2
        )
        - Q(2475, 2048) * z2 * z2,
    )


def check(f, z):
    beta = 1 - f**3
    P = (run(f, z, -1) - run(f, z, 1)) / beta**2
    a, b, c = coefficients(beta, z * z)
    target = {(15, 0): a, (19, 0): f * f * b, (21, 0): c}
    observed = {k: v for k, v in P.items() if k[0] <= 21}
    require(observed == target, f"coefficient mismatch at {f}, {z}")
    return observed


def validate():
    for f in (Q(1, 2), Q(2, 3), Q(3, 4), Q(4, 5)):
        for z in (0, 1, 2):
            check(f, z)
    # Off-grid and reversed-asymmetry checks.
    for z in (Q(7, 3), -Q(7, 3)):
        check(Q(5, 6), z)
    beta = Q(57, 238)
    X = Q(1552, 225)
    P = coefficients(beta, X)
    require(P == (0, 0, Q(1910257373, 135945600)), "exceptional crossing")
    print("Verified twelve interpolation points and two off-grid checks.")
    print("At beta=57/238, z^2=1552/225 the surviving coefficient is", P[2])


if __name__ == "__main__":
    validate()
