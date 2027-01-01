"""Reduced modes and third-order resonant coefficients in the dilation chart."""

from itertools import combinations_with_replacement

from flight import B, box, decode, dot, launch, momentum, require
from flint import acb as C
from flint import acb_mat as CM
from flint import arb_mat as RM
from prove import parse

J = RM([[0, 0, 1, 0], [0, 0, 0, 1], [-1, 0, 0, 0], [0, -1, 0, 0]])
R = RM([[int(i == j) * (1 if i < 2 else -1) for j in range(4)] for i in range(4)])
IDENTITY = R * R
IND = range(4)
PAIRS = tuple(combinations_with_replacement(IND, 2))
TRIPLES = tuple(combinations_with_replacement(IND, 3))


def reduced(proof):
    data = decode(proof)
    m = data[3]
    _, raw = parse(proof["output"])

    def get(name):
        b = raw[name]
        return box((b.lo, b.hi))

    U = RM([[get(f"U{i}{j}") for j in range(8)] for i in range(8)])
    q = [get(k) for k in ("rx", "ry", "sx", "sy")]
    a = [get(f"a{i}") for i in IND]
    d = dot(q, momentum(a, m))[0]
    require(d < 0, "brake not transverse")
    dx, dy = q[2] - q[0], q[3] - q[1]
    length = dx * dx + dy * dy
    require(length > 0, "gauge")
    x, y = -(q[0] + q[2]) / 2, -(q[1] + q[3]) / 2
    columns = []
    for k in IND:
        b = launch(data, (k, k, k))[1]
        u = [sum((U[i, j] * b[j] for j in range(8)), B(0)) for i in range(8)]
        h = -dot(q, momentum(u[4:], m))[0] / d
        p = momentum([u[i + 4] + a[i] * h for i in IND], m)
        t, w = u[2] - u[0], u[3] - u[1]
        nx, ny = -(u[0] + u[2]) / 2, -(u[1] + u[3]) / 2
        shapeX, shapeY = (dx * x + dy * y) / length, (dx * y - dy * x) / length
        bx = nx - t * shapeX + w * shapeY
        by = ny - t * shapeY - w * shapeX
        px, py = p[0] + p[2], p[1] + p[3]
        columns.append(
            [
                (dx * bx + dy * by) / length,
                (dx * by - dy * bx) / length,
                -dx * px - dy * py,
                dy * px - dx * py,
            ]
        )
    A = RM(columns).transpose() * 256
    require((A.transpose() * J * A).overlaps(J), "half return not symplectic")
    return A


def pairing(v):
    return sum(v[i].real * v[i + 2].imag - v[i + 2].real * v[i].imag for i in (0, 1))


def eigen(A, z):
    # The two real spectral projectors are linear polynomials in P + P^{-1}.
    Pm = -R * J * A.transpose() * J * R * A
    Z = Pm + R * Pm * R
    require(-2 < z[0] and z[0] < z[1] and z[1] < 2, "unresolved ellipticity")
    require(
        ((Z - IDENTITY * z[0]) * (Z - IDENTITY * z[1])).overlaps(IDENTITY * 0),
        "spectral identity",
    )
    columns = []
    lam = []
    for i in (0, 1):
        a, b = z[i], z[1 - i]
        eig = C(a / 2, (1 - a * a / 4).sqrt())
        pr = (Z - IDENTITY * b) / (a - b)
        j = max(IND, key=lambda j: sum(float(pr[k, j]) ** 2 for k in IND))
        col = CM([[pr[k, j]] for k in IND])
        w = (CM(Pm) - CM(IDENTITY) * eig.conjugate()) * col
        vec = [w[k, 0] for k in IND]
        # Reversibility permits real position and imaginary momentum.
        t = j % 2
        pivot = vec[t] if j < 2 else -C(0, 1) * vec[t + 2]
        require(not pivot.contains(0), "singular eigenvector")
        vec = [x / pivot for x in vec]
        require(
            all((x.imag if k < 2 else x.real).contains(0) for k, x in enumerate(vec)),
            "reversal",
        )
        vec = [C(x.real, 0) if k < 2 else C(0, x.imag) for k, x in enumerate(vec)]
        require(not pairing(vec).contains(0), "Krein sign")
        columns.extend([vec, [x.conjugate() for x in vec]])
        lam.extend([eig, eig.conjugate()])
    V = CM(columns).transpose()
    require(not V.det().contains(0), "dependent modes")
    require(
        all(
            (sum((Pm[i, k] * V[k, j] for k in IND), C(0)) - lam[j] * V[i, j]).contains(0)
            for i in IND
            for j in IND
        ),
        "eigensystem",
    )
    return V, lam, [pairing(columns[i]) for i in (0, 2)]


def multiply(f, g, order=3):
    out = {}
    for left, x in f.items():
        for right, y in g.items():
            if len(left) + len(right) > order:
                continue
            key = tuple(sorted(left + right))
            out[key] = out.get(key, 0) + x * y
    return out


def substitute(H, V):
    # Compute H2(V)+H3(V) through order three, V(0)=0.
    result = [{} for _ in IND]
    for monomial in PAIRS + TRIPLES:
        p = multiply(V[monomial[0]], V[monomial[1]])
        if len(monomial) == 3:
            p = multiply(p, V[monomial[2]])
        for j in IND:
            t = H[j][monomial]
            for key, x in p.items():
                result[j][key] = result[j].get(key, 0) + t * x
    return result


def check_symplectic(H):
    # Through quadratic order this uses the entire cubic jet.
    def diff(row, i):
        return {
            m[: m.index(i)] + m[m.index(i) + 1 :]: x * m.count(i)
            for m, x in H[row].items()
            if i in m
        }

    for i, j in PAIRS:
        if i == j:
            continue
        residual = {(): -J[i, j]}
        for k in IND:
            s = 1 if k < 2 else -1
            for key, x in multiply(diff(k, i), diff((k + 2) % 4, j), 2).items():
                residual[key] = residual.get(key, 0) + s * x
        require(all(x.contains(0) for x in residual.values()), "non-symplectic jet")


def twist(A, H, z):
    # Solve H R W(G) = R H W directly for W2, then the resonant part of G3.
    # The left divisor is A R V (Lambda^m IDENTITY - Lambda) in modal coordinates.
    for i in IND:
        for j in IND:
            require(A[i, j].overlaps(H[i][j,]), "linear mismatch")
            H[i][j,] = A[i, j]
    check_symplectic(H)
    V, lam, areas = eigen(A, z)
    inv = (CM(A * R) * V).inv()
    W = [{(j,): V[i, j] for j in IND} for i in IND]

    def phase(m):
        r = C(1)
        for k in m:
            r *= lam[k]
        return r

    def homological():
        backwards = [{m: R[i, i] * v * phase(m) for m, v in W[i].items()} for i in IND]
        forward = substitute(H, W)
        reverse = substitute(H, backwards)

        def rhs(m):
            return inv * CM([[R[i, i] * forward[i][m] - reverse[i][m]] for i in IND])

        return rhs

    rhs = homological()
    for m in PAIRS:
        b = rhs(m)
        factors = [phase(m) - w for w in lam]
        require(all(not x.contains(0) for x in factors), "quadratic resonance")
        w = V * CM([[b[k, 0] / factors[k]] for k in IND])
        for i in IND:
            W[i][m] = w[i, 0]
    rhs = homological()
    values = []
    for i in (0, 2):
        row = []
        for j in (0, 2):
            b = rhs(tuple(sorted((i, j, j + 1))))
            v = b[i, 0] / lam[i]
            require(v.real.contains(0), "radial cubic drift")
            # Physical actions, in the orientation dx wedge dp = dI wedge dphi.
            row.append(-v.imag * (256**2) / (2 * areas[j // 2]))
        values.append(row)
    require(values[0][1].overlaps(values[1][0]), "twist asymmetry")
    common = values[0][1].intersection(values[1][0])
    values[0][1] = values[1][0] = common
    det = values[0][0] * values[1][1] - common**2
    require(all(t.is_finite() for row in values for t in row), "nonfinite normal form")
    return values, det, areas


def full_return(H, A):
    """Invert the half map by homogeneous degree, then reflect it."""
    inv = -J * A.transpose() * J
    linear = R * inv * R * A
    # Solve H(R F) = R H for F, expanding F = L + F2 + F3.
    F = [{(j,): linear[i, j] for j in IND} for i in IND]
    for group in PAIRS, TRIPLES:
        left = substitute(H, [{m: x * R[i, i] for m, x in f.items()} for i, f in enumerate(F)])
        for m in group:
            b = RM([[R[i, i] * H[i][m] - left[i][m]] for i in IND])
            values = R * inv * b
            for i in IND:
                F[i][m] = values[i, 0]
    check_symplectic(F)
    return F


def direct_check(H, A, z):
    """Cross-check via a full return, eliminating quadratics in diagonal variables."""
    F = full_return(H, A)
    V, lam, area = eigen(A, z)
    inv = V.inv()
    Vlin = [{(j,): V[i, j] for j in IND} for i in IND]
    nonlinear = substitute(F, Vlin)
    terms = [{} for i in IND]
    for m in PAIRS + TRIPLES:
        coef = inv * CM([[f[m]] for f in nonlinear])
        for i in IND:
            terms[i][m] = coef[i, 0]
    trans = [{(i,): C(1)} for i in IND]
    for i in IND:
        for a, b in PAIRS:
            trans[i][a, b] = terms[i][a, b] / (lam[a] * lam[b] - lam[i])
    result = substitute(terms, trans)
    mat = []
    for i in (0, 2):
        row = []
        for j in (0, 2):
            key = tuple(sorted((i, j, j + 1)))
            coeff = result[i][key] / lam[i]
            require(coeff.real.contains(0), "full-map radial drift")
            row.append(-coeff.imag * 256**2 / (2 * area[j // 2]))
        mat.append(row)
    return mat, mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]
