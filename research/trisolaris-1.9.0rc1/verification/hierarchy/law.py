"""Rational bounds on the whole family. See README.md for the analytic steps."""

from fractions import Fraction as Q


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def bound(u=Q(1, 48), d=Q(76, 1000)):
    a, b = Q(958, 1000), Q(1042, 1000)
    rv, rw, rm, rt = [Q(i, 65536) for i in (214, 1830, 3280, 350)]
    require(0 < u <= Q(1, 48) and d**3 >= u * u, "frequency range")
    H = Q(11, 7) / (1 - u) + rt
    eta = H - Q(11, 7)
    c0 = 1 / (1 / (1 - u) + 2 * rt / 3)
    c1 = 1 / (1 / (1 + u) - 2 * rt / 3)
    K = 1 + 4 * eta**2 / (1 - eta**2 / 2)
    beta = (1 + rm) ** 3 * u**2
    eps = (1 + rm) * d
    G = Q(3, 4) * b**2 / a**4
    J = u * (1 + rw) + b * H * G * beta * eps**2
    U = 3 * J**2 / a**4 + 2 * beta / a**3
    Z = (2 + 2 * J * b * H / a**3) * G / (1 - U * H**2 / 2)
    rho = Z * H**2 / 2 * beta * eps**2
    require(U * H**2 / 2 < 1 and 1 - rho > a, "outer radius")
    delta = b - 1
    for _ in range(3):
        P = 1 + delta
        A = 2 * P / a**3
        D = P * A
        L = 1 + rv + H * D * beta
        alpha = (1 - delta) ** (-3) - 1
        require(K * alpha < 1, "radial bootstrap")
        rad = K * (A + H * D * L / (1 - delta) ** 3) / (1 - K * alpha)
        # Outward rounding to contain rational size.
        delta = min(delta, Q(-((-2 * rad * beta * 10**12) // 1), 10**12))
    P = 1 + delta
    A = 2 * P / a**3
    D = P * A
    L = 1 + rv + H * D * beta
    alpha = (1 - delta) ** (-3) - 1
    phase = (
        H
        / 4
        * (
            H * D * beta / (1 - delta) ** 2
            + L * ((1 - delta) ** (-2) - P ** (-2))
            + b * H * G * beta * eps**2 / a**2
            + 4 * J * rho / a**3
        )
    )

    def shape(k):
        return max(P**k / (1 - rho) ** 3 - 1, 1 - (1 - delta) ** k / (1 + rho) ** 3)

    err = eps**2 * P**3 / a**5
    ef = err + 2 * shape(1) + 3 * phase
    # Angular means force the outer scale M close to one, uniformly in the mass.
    B = delta + P**3 * A * beta + 2 * L * D * H * beta
    low = (1 - B) / P**4
    high = (1 + B) / (1 - delta) ** 4
    c0 = max(c0, (1 - u) * (1 - B) / P**2)
    c1 = min(c1, (1 + u) * (1 + B / 2) / (1 - delta) ** 2)
    el = H / 2 * (2 * L * P * err + 3 * (min(L - 1, B) + L * shape(2) + 2 * phase))
    lam = Q(3, 2) / c0
    small = (Q(3, 2) / c1 + Q(3, 2)) / (4 * c1**2 - 1)
    large = (lam + Q(3, 2)) / (4 * c0**2 - 1)
    require(K * alpha < 1, "radial remainder")
    remainder = K * (ef + el + alpha * (lam + el + Q(1, 2) + large)) / (1 - K * alpha)
    potential = (
        remainder
        + (2 * delta + delta**2) / (1 - delta) ** 2 * (large + remainder)
        + shape(2)
        + Q(3, 2) * phase
        + eps**2 * P**4 / (4 * a**5)
        + 2 * Z * H**2 * beta / a**2
    )
    outer = (1 + rho) ** 3 * (Z + G) * eps**2
    require(1 - rho > outer and B < 1, "angular comparison")
    m3lo = max((1 - rm) ** 3, low * (1 - rho) ** 4 / (1 + rho + outer))
    m3hi = min((1 + rm) ** 3, high * (1 + rho) ** 4 / (1 - rho - outer))
    sigma = max(delta, rho + eps * P / 2)
    lower = (small + Q(3, 4) - potential) * (1 - sigma) * m3lo
    upper = (large + Q(3, 4) + 2 * potential) * (1 + sigma) * m3hi
    clock = 2 * (1 + u) * rt / 3
    tlo2 = max((1 - clock) ** 2, 1 / high) * m3lo / (1 + sigma) ** 3
    thi2 = min((1 + clock) ** 2, 1 / low) * m3hi / (1 - sigma) ** 3
    return {k: v for k, v in locals().items() if isinstance(v, Q)}


if __name__ == "__main__":
    z = bound()
    print({k: round(float(x), 7) for k, x in z.items()})
