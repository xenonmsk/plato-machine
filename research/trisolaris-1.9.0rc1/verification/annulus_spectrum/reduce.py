"""Remove symmetry modes before powering the relative half-period map."""

from transport import bind, require

# Importing transport exposes the sibling Jacobi proof modules.
# isort: split
from audit import parse
from flint import arb as B
from flint import arb_mat, ctx, fmpq


def matrix(n, f):
    return arb_mat([[f(i, j) for j in range(n)] for i in range(n)])


def trace(m):
    return sum(m[i, i] for i in range(m.nrows()))


def ball(words):
    require(len(words) == 4 and all(len(t) < 190 for t in words), "bad dyadic ball")
    m, e, r, f = map(lambda v: int(v, 16), words)
    require(max(abs(e), abs(f)) < 4096 and r >= 0, "bad exponents")
    return B((m, e), (r, f))


def decode(row, record):
    require(record == bind(row, record["raw"]), "wrong receipt or source digest")
    p, n, steps, power = row["inputs"]
    header, *lines, stop = record["raw"].splitlines()
    require(
        header == f"jacobi-tangent 1 {steps} {power} 22 224" and stop == "complete",
        "bad profile",
    )
    params = parse(row["raw"], row["inputs"])
    data = {}
    for line in lines:
        key, *fields = line.split()
        require(key not in data, "duplicate key")
        data[key] = ball(fields)
    require(len(data) == 92, "bad field count")
    coords = []
    for i in range(4):
        k = f"z{i}"
        x = data[k]
        m, e = x.man_exp()
        base = params[k]
        require(
            x.is_exact()
            and base.lo == base.hi
            and int(m) * type(base.lo)(2) ** int(e) == base.lo,
            "wrong root centre",
        )
        coords.append(x + B(0, (1, -power)))
    J = matrix(8, lambda i, j: data[f"J{i}{j}"])
    Z = matrix(4, lambda i, j: data[f"Z{i}{j}"])
    state = [data[f"f{i}"] for i in range(8)]
    return coords, J, Z, state


def half(J, weights, config1, config0):
    d = len(weights)
    form = matrix(
        2 * d, lambda i, j: weights[i] if i + d == j else -weights[j] if j + d == i else B(0)
    )
    ident = matrix(2 * d, lambda i, j: int(i == j))

    def check_zero(m, label):
        require(all(m[i, j].contains(0) for i in range(2 * d) for j in range(2 * d)), label)

    check_zero(J.transpose() * form * J - form, "symplectic defect")

    def reverse(c):
        return matrix(
            2 * d,
            lambda i, j: (
                c[i][j] if max(i, j) < d else -c[i - d][j - d] if min(i, j) >= d else B(0)
            ),
        )

    start, end = reverse(config0), reverse(config1)
    inv = J.inv()
    check_zero(inv * J - ident, "inverse defect")
    return start * inv * end * J


def krein(P, weights, other, phase, planar):
    """Project onto one real mode, then use the orientation of the physical eigenvalue."""
    d = len(weights)
    ident = matrix(2 * d, lambda i, j: int(i == j))
    Q = P * P - other * P + ident
    if planar:
        Q = (P - ident) * (P - ident) * Q
    PQ = P * Q
    sense = phase.sin()
    require(not sense.contains(0), "ambiguous eigenvalue orientation")
    signs = set()
    for j in range(2 * d):
        area = (
            sum(
                weights[i] * (Q[i, j] * PQ[i + d, j] - Q[i + d, j] * PQ[i, j]) for i in range(d)
            )
            * sense
        )
        if not area.contains(0):
            signs.add(1 if area > 0 else -1)
    require(len(signs) == 1, "unresolved Krein signature")
    return signs.pop()


def physical(row, record):
    ctx.prec = 256
    p, n, *_ = row["inputs"]
    (v, w, e, h), J, Z, end = decode(row, record)
    beta = 4 / (3 * e * e)
    require(not (v + beta * w).contains(0), "zero angular momentum")
    phi = B.pi() * n / (2 * (p - n))
    s, c = phi.sin(), phi.cos()
    x, y, a, b, u, t, d, f = end
    residual = [x * c + y * s, t * c - u * s, b * c - a * s, d * c + f * s]
    require(
        all(z.contains(0) for z in residual) and y * c - x * s > 0 and a * c + b * s > 0,
        "endpoint alignment",
    )
    C, S = (2 * phi).cos(), (2 * phi).sin()
    planar = half(
        J,
        [1, 1, beta, beta],
        [[-C, -S, 0, 0], [-S, C, 0, 0], [0, 0, C, S], [0, 0, S, -C]],
        [[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, 1, 0], [0, 0, 0, -1]],
    )
    vertical = half(Z, [1, beta], [[-1, 0], [0, 1]], [[1, 0], [0, 1]])
    require(not (v - w).contains(0), "dependent planar symmetry fields")

    def action(mat, incoming, outgoing):
        require(
            all(
                (sum(mat[i, j] * z for j, z in enumerate(incoming)) - target).contains(0)
                for i, target in enumerate(outgoing)
            ),
            "symmetry direction mismatch",
        )

    # Time translation and rotation of the entire triangle.
    a0 = (1 - e / 2) ** -2
    b0 = (1 + e / 2) ** -2
    flow = [0, v, 0, w, -1 + e * e * (a0 - b0) / 2, 0, -3 * e**3 * (a0 + b0) / 4, 0]
    rotation = [0, 1, 0, 1, -v, 0, -w, 0]
    action(planar, flow, flow)
    action(planar, rotation, rotation)
    # Tilts about two independent in-plane axes.
    tilt_x = [1, 1, 0, 0]
    tilt_y = [0, 0, v, w]
    action(Z, tilt_x, [x, a, u, d])
    action(Z, tilt_y, [y, b, t, f])
    action(vertical, tilt_x, [C, C, -S * v, -S * w])
    action(vertical, tilt_y, [S, S, C * v, C * w])
    # Match both speed columns to the shooting certificate.
    ref = parse(row["raw"], row["inputs"])
    for j, col in enumerate((5, 7)):
        projections = [
            J[0, col] * c + J[1, col] * s,
            J[5, col] * c - J[4, col] * s,
            J[3, col] * c - J[2, col] * s,
            J[6, col] * c + J[7, col] * s,
        ]
        for i, projection in enumerate(projections):
            bnd = ref[f"J{i}{j}"]
            require(
                projection.upper() >= B(fmpq(bnd.lo.numerator, bnd.lo.denominator)),
                "lower comparison",
            )
            require(
                projection.lower() <= B(fmpq(bnd.hi.numerator, bnd.hi.denominator)),
                "upper comparison",
            )
    total = trace(planar) - 4
    disc = 2 * trace(planar * planar) - total**2
    require(disc > 0, "planar discriminant")
    gap = disc.sqrt()
    reduced = [(total - gap) / 2, (total + gap) / 2, trace(vertical) - 2 * C]
    require(all(-2 < b < 2 for b in reduced), "relative mode outside open band")
    raw = [(b / 2).acos() * (2 * (p - n)) for b in reduced]
    full = [2 * x.cos() for x in raw]
    require(
        all(-2 < b < 2 for b in full)
        and all(not u.overlaps(t) for i, t in enumerate(full) for u in full[:i]),
        "unresolved full-period simplicity",
    )
    angles = [(b / 2).acos() / (2 * B.pi()) for b in full]
    signs = [krein(planar, [1, 1, beta, beta], reduced[1 - i], raw[i], True) for i in range(2)]
    signs.append(krein(vertical, [1, beta], 2 * C, raw[2], False))
    return reduced, full, angles, signs
