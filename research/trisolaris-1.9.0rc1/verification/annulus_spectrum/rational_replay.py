"""Cross-check relative and physical indices by fractions without a matrix inverse."""

from fractions import Fraction as Q
from math import ceil, floor

from transport import require

# isort: split
from audit import Box, parse

UNIT = 2**232


def outward(x):
    return Box(Q(floor(x.lo * UNIT), UNIT), Q(ceil(x.hi * UNIT), UNIT))


def power(t, m):
    """Trace of a determinant-one pair after m iterations."""
    a, b = Box(2), t
    for bit in bin(m)[2:]:
        middle = outward(a * b - t)
        if bit == "0":
            a, b = outward(a.square() - 2), middle
        else:
            a, b = middle, outward(b.square() - 2)
    return a


def relative(J, reflections, signs, W):
    d = len(W)
    n = 2 * d

    # Use J^{-1}=Omega^{-1} J^T Omega for the true flow.
    def inverse_entry(i, j):
        factor = signs[i % d] * (1 if i < d else -1)
        permuted = J[(j + d) % n][(i + d) % n]
        if (i < d) != (j < d):
            factor = -factor
        return outward(factor * permuted * W[j % d] / W[i % d])

    def reflect(i, j):
        a = sum(
            f * J[idx + (i // d) * d][j] for idx, f in enumerate(reflections[i % d]) if f != 0
        )
        return outward(a if i < d else -a)

    left = [[inverse_entry(i, j) for j in range(n)] for i in range(n)]
    right = [[reflect(i, j) for j in range(n)] for i in range(n)]
    return [
        [
            outward(sum(x * y for x, y in zip(row, col, strict=True)))
            for col in zip(*right, strict=True)
        ]
        for row in left
    ]


def indices(row, record):
    p, n, steps, power_bits = row["inputs"]
    source = parse(row["raw"], row["inputs"])
    eps = source["z2"] + Box(-Q(1, 2**power_bits), Q(1, 2**power_bits))
    beta = outward(Box(4) / (3 * eps.square()))
    raw = {}
    for line in record["raw"].splitlines()[1:-1]:
        key, *fields = line.split()
        a, b, c, d = map(lambda x: int(x, 16), fields)
        mid, rad = a * Q(2) ** b, c * Q(2) ** d
        raw[key] = Box(mid - rad, mid + rad)

    def mat(name, d):
        return [[raw[f"{name}{i}{j}"] for j in range(d)] for i in range(d)]

    c, s = source["cos"], source["sin"]
    C, S = outward(c.square() - s.square()), outward(2 * s * c)
    P = relative(
        mat("J", 8),
        [[-C, -S, 0, 0], [-S, C, 0, 0], [0, 0, C, S], [0, 0, S, -C]],
        [1, -1, 1, -1],
        [Box(1), Box(1), beta, beta],
    )
    V = relative(mat("Z", 4), [[-1, 0], [0, 1]], [1, 1], [Box(1), beta])
    # Second elementary symmetric function by principal minors.
    total = sum(P[i][i] for i in range(8)) - 4
    e2 = sum(P[i][i] * P[j][j] - P[i][j] * P[j][i] for i in range(8) for j in range(i))
    product = e2 - 8 - 4 * total
    delta = (total.square() - 4 * product).sqrt()
    roots = [(total - delta) / 2, (total + delta) / 2, sum(V[i][i] for i in range(4)) - 2 * C]
    return roots, [power(x, 2 * (p - n)) for x in roots]


def check(row, record, values):
    for vector, expected in zip(indices(row, record), values[:2], strict=True):
        for x, y in zip(vector, expected, strict=True):

            def exact(t):
                m, e = t.man_exp()
                return int(m) * Q(2) ** int(e)

            require(
                x.overlaps(Box(exact(y.lower()), exact(y.upper()))),
                "independent index calculation disagrees",
            )
            require(x.lo > -2 and x.hi < 2, "independent band unresolved")
        require(
            all(not a.overlaps(b) for j, a in enumerate(vector) for b in vector[:j]),
            "independent indices overlap",
        )
