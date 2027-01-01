"""Enclose the odd part of the mean action on a complex contrast disk."""

from fractions import Fraction as Q

from formal import approximate, beta, d, mon, require
from majorants import tails


def ceil(x):
    return Q(-((-x * 10**64) // 1), 10**64)


def bound(S, fl, fh, cap, rad=Q(3, 5)):
    low_f, h, T = Q(fl, 1000), Q(fh, 1000), Q(cap, 1000)
    Z = Q(2627, 1000) + rad
    U = T**3
    e = h * T**2
    D = T * Z / low_f
    B = 1 - 2 * ((low_f + h) / 2) ** 3 + h**3
    require(0 < D < 1 and 0 < low_f < h < 1 and 0 < T < Q(1, 3), "domain")
    t = tails(S, T, low_f, h, Z)
    X = ceil(t["X"]) + Q(1, 10**6)
    Y = ceil(t["Y"]) + Q(1, 10**6)
    H = 1 + X
    R = 1 / (1 - Y - e * H)
    require(R > 0, "gravity singularity")
    K = ((2 + U) ** 2 + 2) / (1 - U) ** 2 / (2 - U) / U
    P = 1 / (1 - 2 * U) ** 2
    weight = Q(1, 16)
    Xeven = ceil(t["xe"]) + Q(1, 10**6)
    xx = (
        6 * (Xeven + X * weight)
        + 12 * X**2 / (1 - X) ** 4 * (1 + weight)
        + 2 * B * U**2 * (1 + D) * R**3 * (1 + weight)
    )
    exx = 6 * X / (1 - X) ** 4 + 2 * B * U**2 * (1 + D) * R**3
    evenK = ((3 - 2 * U) ** 2 + 2) / ((2 - 2 * U) ** 2 * ((2 - 2 * U) ** 2 - 1))
    xy = 6 * B * U**2 * (1 + D) * H * R**4
    mass = (1 + D**2) * (1 + D) / 4
    yx = 6 * R**4 * mass * e**2 * H
    yy = 6 * Y / (1 - Y) ** 4 + 12 * R**5 * mass * e**2 * H**2
    ex, em, ey = [ceil(t[i]) for i in ("Ex", "Em", "Ey")]

    def step(dx, dm, dw):
        gx = xx * dx + xy * (dm + dw)
        gy = yx * (1 + weight) * dx + yy * (dm + dw)
        return (
            max(
                K * (ex + gx), evenK * (ex + exx * (1 + weight) * dx + xy * (dm + dw)) / weight
            ),
            (em + gy) / 3,
            P * (ey + U**2 * (gy + 2 * dw)),
        )

    z = [Q(0)] * 3
    for j in range(40):
        cur = step(*z)
        if all(a < b for a, b in zip(cur, z, strict=True)):
            break
        z = [ceil(Q(11, 10) * a) for a in cur]
    dx, dm, dw = z
    score = max(a / b for a, b in zip(step(*z), z, strict=True))
    dx = dx * (1 + weight)
    require(
        score < 1 and dx < Q(1, 10**6) and dm + dw < Q(1, 10**6),
        f"contraction {float(score)} {float(dx)}",
    )
    # Trapezoid rule on the first variation. The kinetic part is quadratic.
    err = ((1 + D * D) * ex * dx + 4 * B / low_f**2 * (T**2 * em * dm + ey * dw / T**4)) / 2
    err += (
        (1 + D * D) * dx**3 / (1 - X) ** 4
        + 4 * B * T**2 / low_f**2 * (1 + D) * R**4 * (dm + dw + e * dx) ** 3
    ) / 2
    rem = (
        2
        * (err + t["raw"] + sum(v for k, v in t["odd"] if k >= 19))
        / ((1 - h**3) ** 2 * T**15)
    )
    lower = (1 - D**2) * Q(225, 256) * rad * (2 * Q(2626, 1000) - rad)
    return dict(
        score=score,
        dx=dx,
        dm=dm,
        dw=dw,
        rem=rem,
        lower=lower,
        odd=X / U,
        even=(t["xe"] + dx) / U**2,
        mean=(t["Y"] + dm) / (low_f * T * T) ** 2,
        wave=(t["yw"] + dw) / (low_f * T * T) ** 2,
    )


def leading(S):
    ref = (1 - d * d) * (Q(97, 16) - Q(225, 256) * mon(b=2)) * beta * beta
    got = {(k - 15, j, f, z): -2 * v for (k, j, f, z), v in S[-1].items() if k % 2 and k <= 17}
    require(got == ref, "wrong low order terms")


if __name__ == "__main__":
    S = approximate()
    leading(S)
    for pars in [(870, 877, 167), (790, 800, 101), (940, 945, 72), (720, 722, 184)]:
        r = bound(S, *pars)
        print(pars, {k: "%.5g" % float(v) for k, v in r.items()})
