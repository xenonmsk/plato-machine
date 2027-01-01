"""Numerical control of the released decimal interval midpoints in inertial coordinates."""

import json
from decimal import Decimal as D
from decimal import localcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent


def convolve(x, y, k, lo=0, skip=0):
    return sum((x[j] * y[k - j] for j in range(lo, k + 1 - skip)), D(0))


def step(q, v, m, h, order=31):
    """Taylor step in physical time using reciprocal and square-root recursions."""
    pos = [[x, y * h] for x, y in zip(q, v, strict=True)]
    pairs = [(i, j, [], [], [], [], [], []) for i, j in ((0, 1), (0, 2), (1, 2))]
    for k in range(order - 1):
        acc = [D(0)] * 6
        for i, j, x, y, d, g, w, f in pairs:
            x.append(pos[2 * j][k] - pos[2 * i][k])
            y.append(pos[2 * j + 1][k] - pos[2 * i + 1][k])
            d.append(convolve(x, x, k) + convolve(y, y, k))
            g.append(1 / d[0] if k == 0 else -convolve(d, g, k, 1) / d[0])
            w.append(g[0].sqrt() if k == 0 else (g[k] - convolve(w, w, k, 1, 1)) / (2 * w[0]))
            f.append(convolve(g, w, k))
            for z, series in enumerate((x, y)):
                a = convolve(series, f, k)
                acc[2 * i + z] += a * m[j]
                acc[2 * j + z] -= a * m[i]
        for r, a in zip(pos, acc, strict=True):
            r.append(a * h * h / ((k + 1) * (k + 2)))
    return [sum(r) for r in pos], [sum(j * x for j, x in enumerate(r)) / h for r in pos]


def start(row):
    def middle(pair):
        return sum(map(D, pair)) / 2

    q = [x for u in row["x"] for x in (middle(u), D(0))]
    v = [x for u in row["vy"] for x in (D(0), middle(u))]
    p, n, _ = row["winding_12_13_23"]
    time = middle(row["period"]) / (2 * (p - n))
    return [q[0], q[2], v[1], v[3], time]


def residual(row, z):
    masses = row["masses"]
    p, n, _ = row["winding_12_13_23"]
    a, b, c = masses
    x, y, u, w, time = z
    q = [x, D(0), y, D(0), -(a * x + b * y) / c, D(0)]
    v = [D(0), u, D(0), w, D(0), -(a * u + b * w) / c]
    energy = (
        1
        + sum(m * v[2 * i + 1] ** 2 / 2 for i, m in enumerate(masses))
        - sum(
            masses[i] * masses[j] / abs(q[2 * i] - q[2 * j])
            for i, j in ((0, 1), (0, 2), (1, 2))
        )
    )
    for _ in range(12):
        q, v = step(q, v, masses, time / 12)
    # The second alignment lies on the ray at phi=pi*n/(p-n).
    phi = D("3.141592653589793238462643383279502884197169399375105820974944") * n / (p - n)
    sin, cos = D(0), D(0)
    c = D(1)
    for j in range(40):
        term = -c if j % 4 >= 2 else c
        if j % 2:
            sin += term
        else:
            cos += term
        c *= phi / (j + 1)
    return [energy] + [
        x[2 * i] * a + x[2 * i + 1] * b
        for x, a, b in ((q, -sin, cos), (v, cos, sin))
        for i in range(2)
    ]


def solve(rows):
    # Gauss-Jordan with partial pivoting on a five-by-six augmented matrix.
    for j in range(5):
        best = max(range(j, 5), key=lambda i: abs(rows[i][j]))
        rows[j], rows[best] = rows[best], rows[j]
        rows[j] = [x / rows[j][j] for x in rows[j]]
        for i in range(5):
            if i != j:
                rows[i] = [x - rows[i][j] * y for x, y in zip(rows[i], rows[j], strict=True)]
    return [r[-1] for r in rows]


def refit(row):
    # Both signs start from the same rounded physical period.
    p, n, _ = row["winding_12_13_23"]
    z = [x.quantize(D("1e-17")) for x in start(row)]
    z[-1] = middle_time(row) / (2 * (p - n))
    b = residual(row, z)
    h = D("1e-23")
    columns = []
    for j in range(5):
        test = z.copy()
        test[j] += h
        columns.append([(x - y) / h for x, y in zip(residual(row, test), b, strict=True)])
    delta = solve([list(r) for r in zip(*columns, b, strict=True)])
    new = [x - y for x, y in zip(z, delta, strict=True)]
    res = max(map(abs, residual(row, new)))
    if res > D("1e-24"):
        raise ValueError(f"numerical refit residual {res}")
    return new[-1] * (2 * (p - n)), res


def middle_time(row):
    # Delete the signed difference even for the largest of the six gaps.
    return (sum(map(D, row["period"])) / 2).quantize(D("1e-11"))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 64
        data = json.loads((HERE / "results.json").read_bytes())
        rows = data["launches"]
        residuals = [max(map(abs, residual(r, start(r)))) for r in rows]
        print("Numerical Cartesian alignments", len(rows), "maximum residual", max(residuals))
        if max(residuals) > D("1e-20"):
            raise ValueError("inconsistent half-turn")
        for j, item in enumerate(data["comparisons"]):
            if not item["adjacent"]:
                continue
            positive, negative = rows[2 * j : 2 * j + 2]
            if middle_time(positive) != middle_time(negative):
                raise ValueError("distinct starting clocks")
            a, era = refit(positive)
            b, erb = refit(negative)
            lo, hi = map(D, item["T_minus_T_plus"])
            print(item["p"], b - a, "residual", max(era, erb))
            if not lo <= b - a <= hi:
                raise ValueError("gap outside interval")
