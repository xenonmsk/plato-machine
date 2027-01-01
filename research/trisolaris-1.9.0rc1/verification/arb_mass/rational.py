"""Rational interval checks on a stored mass-box return.

These checks recompute the shooting and spectral inequalities. The C++
integration is the source of the assumed endpoint and tangent enclosures.
"""

from __future__ import annotations

from fractions import Fraction as Q
from math import isqrt


def require(ok, why):
    if not ok:
        raise ValueError(why)


class Interval:
    __slots__ = ("lo", "hi")

    def __init__(self, a, b=None):
        self.lo = Q(a)
        self.hi = self.lo if b is None else Q(b)
        require(self.lo <= self.hi, "Reversed interval")

    def __repr__(self):
        return f"[{self.lo},{self.hi}]"

    def endpoints(self):
        return [str(self.lo), str(self.hi)]

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, b):
        if isinstance(b, Interval):
            return Interval(self.lo + b.lo, self.hi + b.hi)
        return Interval(self.lo + b, self.hi + b)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if isinstance(b, Interval):
            x = (self.lo * b.lo, self.lo * b.hi, self.hi * b.lo, self.hi * b.hi)
        else:
            x = (self.lo * b, self.hi * b)
        return Interval(min(x), max(x))

    __rmul__ = __mul__

    def inverse(self):
        require(self.lo > 0 or self.hi < 0, "Division through zero")
        return Interval(1 / self.hi, 1 / self.lo)

    def __truediv__(self, b):
        return self * b.inverse() if isinstance(b, Interval) else self * (1 / Q(b))

    def overlaps(self, b):
        return max(self.lo, b.lo) <= min(self.hi, b.hi)

    def contains(self, val):
        return self.lo <= val <= self.hi

    def abs_upper(self):
        return max(self.hi, -self.lo)

    def abs_lower(self):
        return max(Q(0), self.lo, -self.hi)

    def square(self):
        return Interval(self.abs_lower() ** 2, self.abs_upper() ** 2)

    def sqrt(self):
        require(self.lo >= 0, "Square root through zero")
        scale = 1 << 640

        def lower(t):
            return isqrt(t.numerator * scale**2 // t.denominator)

        left = lower(self.lo)
        u = lower(self.hi)
        right = u if u * u * self.hi.denominator == self.hi.numerator * scale**2 else u + 1
        return Interval(Q(left, scale), Q(right, scale))


def multiply(a, b):
    cols = list(zip(*b, strict=True))
    return [
        [sum((x * y for x, y in zip(row, col, strict=True)), start=Interval(0)) for col in cols]
        for row in a
    ]


def norm(a):
    return max(sum(v.abs_upper() for v in row) for row in a)


def kinetic(masses):
    a, b, c = masses
    s = a + b + c
    g11, g12, g22 = a * (b + c) / s, -a * b / s, b * (a + c) / s
    inv11, inv12, inv22 = a.inverse() + c.inverse(), c.inverse(), b.inverse() + c.inverse()
    z = Interval(0)

    def block(x, y, w):
        return [[x, z, y, z], [z, x, z, y], [y, z, w, z], [z, y, z, w]]

    return block(g11, g12, g22), block(inv11, inv12, inv22)


def quadratic(sigma, product):
    # z^2-sigma*z+product = 0 with z=lambda+1/lambda.
    delta = sigma.square() - 4 * product
    ell = delta.lo > 0 and sigma.abs_upper() < 4 and delta.hi < (4 - sigma.abs_upper()) ** 2
    unstable = (
        delta.hi < 0
        or sigma.abs_lower() > 4
        or (delta.lo > 0 and delta.lo > max(0, 4 - sigma.abs_lower()) ** 2)
    )
    require(not (ell and unstable), "Inconsistent spectral inequalities")
    return ("simple_elliptic" if ell else "unstable" if unstable else "unresolved"), delta


def nonresonance(indices, order=4):
    """Exclude k*theta1+l*theta2=0 mod 2*pi using z=2*cos(theta).

    A failure gives no conclusion, including for a possible crossing
    of an interval boundary. The cosine comparison covers both signs.
    """

    def multiples(z):
        chain = [Interval(2), z]
        for _ in range(2, order + 1):
            chain.append(z * chain[-1] - chain[-2])
        return chain

    left, right = map(multiples, indices)
    # Factor c_k(z)-2 exactly. Near z=-1 the third-power test
    # otherwise loses the double root in naive interval evaluation.
    roots = {1: (2,), 2: (2, -2), 3: (2, -1), 4: (2, -2, 0)}
    require(1 <= order <= 4, "Only resonances through order four are implemented")
    for k in range(1, order + 1):
        if any(z.contains(r) for r in roots[k] for z in indices):
            return k - 1
        if any(left[i].overlaps(right[k - i]) for i in range(1, k)):
            return k - 1
    return order


def intersection(*enclosures):
    lo, hi = max(z.lo for z in enclosures), min(z.hi for z in enclosures)
    require(lo <= hi, "Disjoint enclosures")
    return Interval(lo, hi)


def transpose(matrix):
    return list(map(list, zip(*matrix, strict=True)))


def determinant(a):
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def inverse(a):
    d = determinant(a)
    return [[a[1][1] / d, -a[0][1] / d], [-a[1][0] / d, a[0][0] / d]]


def hull(m):
    # Limit denominator growth by directed rounding to a dyadic grid.
    k = 1 << 256
    return [[Interval(Q(v.lo * k // 1, k), Q(-(-v.hi * k // 1), k)) for v in row] for row in m]


def canonical_frame(q, a, g):
    # S = span(Jq,a)^perp in the mass metric. At a brake, S x S
    # projects isomorphically onto the four-dimensional quotient.
    rotation = [-q[1], q[0], -q[3], q[2]]
    rhs = hull(multiply([rotation, a], g))

    def cols(pair):
        return [[row[i] for i in pair] for row in rhs]

    pivot = max(
        ((i, j) for i in range(4) for j in range(i + 1, 4)),
        key=lambda pair: determinant(cols(pair)).abs_lower(),
    )
    free = [k for k in range(4) if k not in pivot]
    solved = hull(multiply(inverse(cols(pivot)), cols(free)))
    basis = [None] * 4
    for i in range(2):
        basis[free[i]] = [Interval(int(i == j)) for j in range(2)]
        basis[pivot[i]] = [-t for t in solved[i]]
    require(all(z.contains(0) for row in multiply(rhs, basis) for z in row), "Bad brake frame")
    gram = hull(multiply(transpose(basis), multiply(g, basis)))
    require(determinant(gram).lo > 0, "Singular brake frame")
    dual = hull(multiply(basis, inverse(gram)))
    return basis, dual


def reduced_bounds(q0, a0, q1, a1, g, u):
    # Lift (x,p) to (L x, L (L^t K L)^-1 p), then project the image
    # onto the corresponding canonical coordinates at the other brake.
    l0, v0 = canonical_frame(q0, a0, g)
    l1, v1 = canonical_frame(q1, a1, g)

    def block(i, j):
        left, right = (v1 if i == 0 else l1), (l0 if j == 0 else v0)
        f = [row[j : j + 4] for row in u[i : i + 4]]
        return hull(multiply(multiply(transpose(left), g), multiply(f, right)))

    A, B, C, D = block(0, 0), block(0, 4), block(4, 0), block(4, 4)
    for x, y in ((A, C), (B, D)):
        cross = multiply(transpose(x), y)
        require(cross[0][1].overlaps(cross[1][0]), "Reduced symplectic symmetry failed")
    da, bc = multiply(transpose(D), A), multiply(transpose(B), C)
    for i in range(2):
        for j in range(2):
            require(
                (da[i][j] - bc[i][j]).contains(int(i == j)), "Reduced inverse identity failed"
            )

    # Eigenvalues of 4 D^t A - 2 I = 4 B^t C + 2 I are z1,z2.
    # Evaluate det(Z +/- 2 I) in factored form to reduce cancellation.
    def polynomial(m, x, y, shift):
        sigma = 4 * (m[0][0] + m[1][1]) + 2 * shift
        product = 16 * determinant(x) * determinant(y) + shift * sigma - 4
        return sigma, product

    return polynomial(da, D, A, -2), polynomial(bc, B, C, 2)


def check_spectrum(u, g, invg, reported, charts, integers):
    # Direct block multiplication, without consulting the native trace
    # calculation. The fixed-time half map in (q,p) is symplectic.
    def cut(i, j):
        return [row[j : j + 4] for row in u[i : i + 4]]

    def convert(a):
        return multiply(invg, multiply(transpose(a), g))

    def assemble(a, b):
        return [s + t for s, t in zip(a, b, strict=True)]

    reverse = assemble(convert(cut(4, 4)), convert(cut(0, 4))) + assemble(
        convert(cut(4, 0)), convert(cut(0, 0))
    )
    # reverse is R U^-1 R. Check the block inverse identity using the
    # signs of R explicitly before assembling the monodromy.
    inv = [
        [v if (i < 4) == (j < 4) else -v for j, v in enumerate(row)]
        for i, row in enumerate(reverse)
    ]
    ident = multiply(inv, u)
    require(
        all(v.contains(int(i == j)) for i, row in enumerate(ident) for j, v in enumerate(row)),
        "Rational symplectic inverse check failed",
    )
    mon = multiply(reverse, u)
    trace = sum(mon[j][j] for j in range(8))
    e2 = sum(
        (mon[i][i] * mon[j][j] - mon[i][j] * mon[j][i] for i in range(8) for j in range(i)),
        start=Interval(0),
    )
    sigma = trace - 4
    product = e2 - 8 - 4 * sigma
    status, disc = quadratic(sigma, product)
    trace2 = trace.square() - 2 * e2
    require(
        trace.overlaps(reported["trace"])
        and trace2.overlaps(reported["trace2"])
        and disc.overlaps(reported["discriminant"]),
        "Disjoint monodromy calculations",
    )
    statuses = {"full": status}
    native = (
        "simple_elliptic"
        if integers["simple"]
        else "unstable"
        if integers["unstable"]
        else "unresolved"
    )
    statuses["native"] = native
    require(not (integers["simple"] and integers["unstable"]), "Conflicting native conclusions")
    require(status == native, "Full spectral tests did not agree")
    reports = {}
    for label, (s, p) in zip(("AD", "BC"), charts, strict=True):
        statuses[label] = quadratic(s, p)[0]
        reports[label] = dict(sigma=s.endpoints(), product=p.endpoints())
        sigma = intersection(sigma, s)
        product = intersection(product, p)
    status, disc = quadratic(sigma, product)
    require(disc.overlaps(reported["discriminant"]), "Disjoint reduced discriminant")
    require(
        all(v in ("unresolved", status) for v in statuses.values()),
        "Conflicting spectral categories",
    )
    roots = []
    if disc.lo > 0:
        roots = [(sigma + sign * disc.sqrt()) / 2 for sign in (-1, 1)]
    return dict(
        classification=status,
        comparisons=statuses,
        reduced=reports,
        trace=trace.endpoints(),
        e2=e2.endpoints(),
        sum_of_indices=sigma.endpoints(),
        product_of_indices=product.endpoints(),
        discriminant=disc.endpoints(),
        reciprocal_indices=[z.endpoints() for z in roots],
        nonresonant_through=nonresonance(roots) if status == "simple_elliptic" else None,
    )


def dynamics(position, masses):
    """Compute three inertial accelerations first, then change frame."""
    points = position[:2], position[2:], [Interval(0)] * 2
    force = [[Interval(0), Interval(0)] for _ in points]
    binding = Interval(0)
    for i, qi in enumerate(points):
        for j in range(i):
            d = [x - y for x, y in zip(qi, points[j], strict=True)]
            r2 = d[0].square() + d[1].square()
            r = r2.sqrt()
            weight = masses[i] * masses[j] / r
            binding += weight
            for k, val in enumerate(d):
                f = weight * val / r2
                force[i][k] -= f
                force[j][k] += f
    acceleration = [
        force[i][k] / masses[i] - force[2][k] / masses[2] for i in (0, 1) for k in (0, 1)
    ]
    return binding, acceleration


def check_invariants(launch, endpoint, masses, u, g, balls, half):
    """Test energy and the two tangent directions fixed by symmetry."""
    initial, start = dynamics(launch, masses)
    final, stop = dynamics(endpoint, masses)
    require(initial.overlaps(final), "Disjoint brake energies")
    require(
        all(v.overlaps(balls[f"a{i}"]) for i, v in enumerate(stop)),
        "Inconsistent force at terminal brake",
    )

    def rotation(q):
        return [-q[1], q[0], -q[3], q[2]]

    zeros = [Interval(0)] * 4
    for left, right in (
        (rotation(launch) + zeros, rotation(endpoint) + zeros),
        (zeros + start, zeros + stop),
        # Differentiating q_c(t)=c q(t/c^(3/2)) at c=1 leaves
        # q at the brake and adds -(3/2)t q'' in the velocity block.
        (launch + zeros, endpoint + [-Q(3, 2) * half * a for a in stop]),
    ):
        image = multiply(u, [[el] for el in left])
        require(
            all(a[0].overlaps(b) for a, b in zip(image, right, strict=True)),
            "Flow, rotation or scaling tangent check failed",
        )

    # Covectors dH and dL at rest must transform contragrediently.
    def lower(v):
        return multiply([v], g)[0]

    for left, right in (
        (lower(start) + zeros, lower(stop) + zeros),
        (zeros + lower(rotation(launch)), zeros + lower(rotation(endpoint))),
    ):
        image = multiply([right], u)[0]
        require(
            all(a.overlaps(b) for a, b in zip(image, left, strict=True)),
            "Energy or momentum differential check failed",
        )
    return initial, start, stop


def verify(balls, integers, values, exponent, massbits):
    x, y, T, *mass = (Q(v) for v in values)
    h = Q(1, 1 << exponent)
    dm = Q(1, 1 << massbits) if massbits else Q(0)
    m = [Interval(a - dm, a + dm) for a in mass]
    for i, v in enumerate(m, 1):
        z = balls[f"mass{i}"]
        require(z.lo > 0 and z.contains(v.lo) and z.contains(v.hi), "Unsupported mass range")
    g, invg = kinetic(m)
    box = {}
    shifts = {}
    for name, val in zip(("x", "y", "half"), (x, y, T / 2), strict=True):
        z = balls[name]
        require(z.lo == z.hi, "Expected dyadic midpoint")
        shifts[name] = str(abs(z.lo - val))
        require(
            abs(z.lo - val) + h < Q("1e-7") * max(1, abs(val)),
            "Corrected box too far from input",
        )
        box[name] = Interval(z.lo - h, z.hi + h)
    require(box["y"].lo > 0 and box["half"].lo > 0, "Unresolved release or return time")
    X, Y = box["x"], box["y"]
    pivot = integers["omitted"]
    q = [balls[k] for k in ("rx", "ry", "sx", "sy")]
    z = multiply(g, [[v] for v in q])
    lever = [-z[1][0], z[0][0], -z[3][0], z[2][0]][pivot]
    require(lever.abs_lower() > 0 and balls["lever"].lo > 0, "Unresolved angular pivot")
    u = [[balls[f"U{i}{j}"] for j in range(8)] for i in range(8)]
    launch = [-X - Q(1, 2), -Y, -X + Q(1, 2), -Y]
    energy, start, stop = check_invariants(launch, q, m, u, g, balls, box["half"])
    invariant = box["half"] * 2 * energy * energy.sqrt()
    require(
        energy.lo > 0
        and energy.overlaps(balls["binding_energy"])
        and invariant.overlaps(balls["T_star"]),
        "Energy normalization failed",
    )
    require(
        balls["distance"].lo > 0 and balls["Dprime_upper"].hi < 0,
        "Unresolved separation or terminal motion",
    )
    C = [[balls[f"C{i}{j}"] for j in range(3)] for i in range(3)]
    require(all(t.hi == t.lo for row in C for t in row), "Preconditioner is not a point")
    J = [
        [-u[i + 4][0] - u[i + 4][2], -u[i + 4][1] - u[i + 4][3], balls[f"a{i}"]]
        for i in range(4)
        if i != pivot
    ]
    residual = [[balls[f"v{i}"]] for i in range(4) if i != pivot]
    r = multiply(C, J)
    for i in range(3):
        r[i][i] -= 1
    delta, eps = norm(r), norm(multiply(C, residual))
    require(delta + eps / h < 1, "Rational contraction test failed")
    require(
        balls["normalized_bound"].hi < 1
        and balls["defect"].hi + balls["contraction"].hi * h < h,
        "Native contraction test failed",
    )
    charts = reduced_bounds(launch, start, q, stop, g, u)
    spectrum = check_spectrum(u, g, invg, balls, charts, integers)
    return dict(
        mass_box=[v.endpoints() for v in m],
        root_box={k: v.endpoints() for k, v in box.items()},
        input_offset=shifts,
        posterior_radius=str(eps / (1 - delta)),
        contraction=str(delta),
        defect=str(eps),
        inclusion_ratio=str(delta + eps / h),
        lever_lower=str(lever.abs_lower()),
        T_star=invariant.endpoints(),
        full_period=(box["half"] * 2).endpoints(),
        spectrum=spectrum,
    )
