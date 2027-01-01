from fractions import Fraction as Q


def require(x, why):
    if not x:
        raise ValueError(why)


def check(
    u, eps, d, beta, odd_cap, E, A=Q(45, 100), W=Q(1, 20), wo=Q(1), we=Q(3), wy=Q(15, 100)
):
    require(
        all(
            type(x) in (Q, int) and x > 0
            for x in (u, eps, d, beta, odd_cap, E, A, W, wo, we, wy)
        ),
        "exact positive caps",
    )
    require(u <= Q(1, 32) and eps < Q(1, 5) and beta <= 1 and d <= 1, "range")
    Z = odd_cap * u + E * u * u
    Y = (A + W) * eps**2
    H = 1 + Z
    R = 1 / (1 - Y - eps * H)
    require(R > 0 and Z < 1, "clearance")
    Odd = ((2 + u) ** 2 + 2) / (1 - u) ** 2 / (2 - u)
    Even = ((3 - 2 * u) ** 2 + 2) / ((2 - 2 * u) ** 2 * ((2 - 2 * u) ** 2 - 1))
    P = 1 / (1 - 2 * u) ** 2

    def tv(z, y):
        return beta * (2 * R**3 * z + 6 * R**4 * H * y)

    D = tv(Z, Y)
    tail = 4 * eps**2 / (1 - eps) ** 2
    co = 6 * odd_cap * E * u + 4 * Z**3 / (1 - Z) ** 2 / u**2
    ce = 3 * (odd_cap**2 + (E * u) ** 2) + 4 * Z**3 / (1 - Z) ** 2 / u**2
    y0 = 3 * Y**2 / (1 - Y) ** 2 / eps**2 + Q(3, 4) * R**4 * H**2
    T = [
        Odd * (co + beta * (3 * d * eps + tail) + D) / odd_cap,
        Even * (ce + beta * (2 + tail) + D) / E,
        y0 / (3 * A),
        P * u**2 * (2 * W + y0) / W,
    ]
    z = wo * u + we * u * u
    y = wy * eps**2
    D = tv(z, y)
    co = 6 * (wo * E + odd_cap * we) * u + 12 * Z**2 * z / (1 - Z) ** 4 / u**2
    ce = 6 * (odd_cap * wo + E * we * u**2) + 12 * Z**2 * z / (1 - Z) ** 4 / u**2
    y0 = 6 * Y * y / (1 - Y) ** 4 / eps**2 + Q(3, 2) * H * R**4 * z + 3 * H**2 * R**5 * y
    T += [
        Odd * (co + D) / wo,
        Even * (ce + D) / we,
        y0 / (3 * wy / 2),
        P * u**2 * (wy + y0) / (wy / 2),
    ]
    return T
