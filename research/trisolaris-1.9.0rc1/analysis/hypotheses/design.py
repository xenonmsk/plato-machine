"""Theory-only screen. Binary arithmetic selects candidates, never certificate signs."""

import math

Z0 = 1552 / 225


def probe(a, b, c, low, high):
    M = a + b
    beta = c / (M + c)
    f = (1 - beta) ** (1 / 3)
    d = (a - b) / M
    p0 = (Z0**0.5 / f / d) ** 3
    if p0 < low or p0 > high:
        return

    def g4(z):
        return (171 / beta - 132) / 256 - 675 / 2048 * z

    def g6(z):
        return (
            2507 / 72
            - 325 / 48 * beta
            + z
            * (-171 / 256 / beta + 34917 / 4096 + 3615 / 1024 * beta - 18225 / 1024 * beta**2)
            - 2475 / 2048 * z * z
        )

    h4 = p0 + 24 / 97 * f * f * g4(Z0) / p0 ** (1 / 3)
    h6 = h4 + 24 / 97 * g6(Z0) / p0
    for n in [1, 2, 3, 5, 7, 11, 17, 31, 53, 89]:
        p = round(n * h6)
        if math.gcd(p, n) != 1 or p > 100000 or p < 8 * n:
            continue
        t = (n / p) ** (1 / 3)
        z = (f * d / t) ** 2
        y0 = 97 / 16 - 225 / 256 * z
        y4 = y0 + f * f * t**4 * g4(z)
        y6 = y4 + t**6 * g6(z)
        label = "A" if y4 * y0 < 0 and y6 * y4 > 0 else "B" if y4 * y6 < 0 else "C"
        yield label + ("+" if y6 > 0 else "-"), y0, y4, y6 / t**8, a, b, c, p, n, p / n, beta


def ranking(low=57, high=900):
    if not 8 <= low <= high <= 100000:
        raise ValueError("slope limits")
    best = {}
    for ws, wb in [(57, 238), (1, 10), (1, 3), (3, 5), (7, 10), (1, 40)]:
        for h in range(1, min(45, 250 // wb + 24)):
            M = (wb - ws) * h
            c = ws * h
            for b in range(1, M // 2):
                a = M - b
                if math.gcd(a, b, c) > 1:
                    continue
                for row in probe(a, b, c, low, high):
                    k = row[0]
                    tag = k + str(ws) + "/" + str(wb)
                    v = abs(row[3])
                    if k[0] in "AB":
                        v = -min(abs(row[1]), abs(row[2]), abs(row[3]) * row[-2] ** (-8 / 3))
                    if tag not in best or best[tag][0] > v:
                        best[tag] = (v, row)
    return {k: r[1] for k, r in best.items()}
