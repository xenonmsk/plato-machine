"""Arb multiple shooting for planar unit-mass brake orbits.

The centre finder is untrusted. Only a fresh enclosure of every flight and
a strict fixed-point inequality can give a successful result.
"""

from __future__ import annotations

import json
import math
import subprocess
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from pathlib import Path

from flint import arb as A
from flint import arb_mat as Matrix
from flint import ctx

NATIVE = Path(__file__).with_name("build") / "leg"
ZERO = A(0)


def ensure(ok, msg):
    if not ok:
        raise ValueError(msg)


def dy(x):
    m, e = x.man_exp()
    return str(m) + ":" + str(e)


def read(s):
    m, e = (int(v) for v in s.split(":"))
    ensure(abs(e) <= 8192 and m.bit_length() < 1200, "dyadic out of range")
    return A((m, e))


def unpack(s):
    m, e, u, d = [int(z, 16) for z in s.split()]
    ensure(u >= 0 and max(abs(e), abs(d)) < 100000, "malformed native result")
    x = A((m, e), (u, d))
    ensure(x.is_finite(), "non-finite ball")
    return x


def span(x):
    return [dy(x.lower()), dy(x.upper())]


def magnitude(v):
    vals = list(v)
    ensure(vals and all(x.is_finite() for x in vals), "nonfinite quantity")
    return max(x.abs_upper() for x in vals)


def number(value):
    ensure(
        type(value) in (int, float, str, Decimal) and len(str(value)) < 500,
        "invalid number type",
    )
    v = Decimal(str(value))
    ensure(
        v.is_finite() and (not v or abs(v.adjusted()) <= 300),
        "nonfinite or out-of-range number",
    )
    return A(str(v))


class Scalar:
    def __init__(self, v, d):
        self.v, self.d = v, d

    def lift(self, b):
        if isinstance(b, Scalar):
            return b
        return Scalar(A(b), [ZERO] * len(self.d))

    def __neg__(self):
        return Scalar(-self.v, [-x for x in self.d])

    def __add__(self, b):
        b = self.lift(b)
        return Scalar(self.v + b.v, [x + y for x, y in zip(self.d, b.d, strict=True)])

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        b = self.lift(b)
        return Scalar(
            self.v * b.v, [x * b.v + y * self.v for x, y in zip(self.d, b.d, strict=True)]
        )

    __rmul__ = __mul__

    def inverse(self):
        ensure(not self.v.contains(0), "uncertain denominator")
        z = 1 / self.v
        return Scalar(z, [-x * z * z for x in self.d])

    def __truediv__(self, b):
        return self * self.lift(b).inverse()

    def __rtruediv__(self, b):
        return self.inverse() * b

    def sqrt(self):
        ensure(self.v > 0, "invalid velocity branch")
        y = self.v.sqrt()
        return Scalar(y, [a / (2 * y) for a in self.d])


def launch(node, energy, side, pad=None):
    def var(i):
        z = node[i]
        if pad is None:
            return z
        return Scalar(z + A(0, pad), [A(int(i == j)) for j in range(4)])

    a, b, u, v = map(var, range(4))
    one = 2 * a + b
    two = a + 2 * b
    if pad is not None:
        ensure(one.v < 0 and two.v > 0 and (b - a).v > 0, "Euler order")
    w = -one * v / two
    potential = 1 / (b - a) - 1 / one + 1 / two
    rad = 4 * (potential + energy) - 3 * u * u - 4 * (v * v + w * w + v * w)
    z = (rad.sqrt() - u) / 2
    null = a * 0
    if not side:
        return [one, null, two, null, 2 * u + z, 2 * v + w, u + 2 * z, v + 2 * w]
    return [-two, null, -one, null, u + 2 * z, v + 2 * w, 2 * u + z, 2 * v + w]


def chart(s):
    a, b, c, d, u, v, w, z = s
    x, y = c - a, d - b
    sq = x * x + y * y
    ensure((sq.v if isinstance(sq, Scalar) else sq) > 0, "undefined shape chart")
    # Divide -(r+s)/2 by the physical edge s-r, then differentiate.
    re = -((a + c) * x + (b + d) * y) / (2 * sq)
    im = -((b + d) * x - (a + c) * y) / (2 * sq)
    p = -(u + w) / 2 - re * (w - u) + im * (z - v)
    q = -(v + z) / 2 - re * (z - v) - im * (w - u)
    return [
        re,
        im,
        (p * x + q * y) / sq,
        (q * x - p * y) / sq,
        ((2 * a - c) * u + (2 * b - d) * v + (2 * c - a) * w + (2 * d - b) * z) / 3,
    ]


def native(mode, cfg, external, values):
    bits, n, m, factor = cfg
    request = " ".join(
        map(str, (mode, bits, n, m, factor, int(external), *(dy(x) for x in values)))
    )
    return request


def invoke(line):
    out = subprocess.run([NATIVE], input=line + "\n", text=True, capture_output=True)
    ensure(out.returncode == 0, out.stderr.strip() or "native error")
    return out.stdout


def prepare(node, energy, i, m, mode, cfg, pad):
    side = i % 2
    initial = launch(node, energy, side)
    info = [x.mid() for x in initial] + [node[4 + side]]
    start = None
    if mode != "shoot":
        start = launch(node, energy, side, pad if mode == "proof" else ZERO)
        if mode == "proof":
            info += [
                (x.v - y.mid()).abs_upper() for x, y in zip(start, initial, strict=True)
            ] + [pad]
    return native(mode, cfg, i in (0, 2 * m - 1), info), initial, start


def decode(mode, init, raw):
    st, *lines = raw.splitlines()
    flag, count = st.split()
    proof = mode == "proof"
    ensure(flag == ("proof" if proof else "estimate") and int(count) > 0, "wrong leg")
    values = [unpack(s) for s in lines]
    ensure(len(values) == {"proof": 89, "linear": 80, "shoot": 8}[mode], "wrong field count")
    point = values[:8]
    report = {"steps": int(count)}
    if mode == "shoot":
        return chart(point), None, report
    box = values[8:16] if proof else point
    k = 16 if proof else 8
    jac = Matrix(8, 8, values[k : k + 64])
    force = values[k + 64 : k + 72]
    _, initial, start = init
    if proof:
        ensure(values[-1] > 0, "collision unresolved")
        report["distance"] = dy(values[-1].lower())
        # The native point starts at a dyadic midpoint. Transport the
        # rounding error through the validated mean-value enclosure.
        err = jac * Matrix(8, 1, [x - x.mid() for x in initial])
        point = [x + err[j, 0] for j, x in enumerate(point)]
        ensure(all(x.overlaps(y) for x, y in zip(point, box, strict=True)), "disjoint endpoint")
        report["brake"] = [span(x) for x in box[:4]]
        report["_tangent"] = jac
        report["_position"] = box[:4]
    partial = (jac * Matrix([a.d for a in start])).tolist()
    z = chart([Scalar(box[j], partial[j] + [force[j]]) for j in range(8)])
    return chart(point), [a.d for a in z], report


def system(legs, m):
    n = 6 * m
    F = Matrix(n, 1)
    J = Matrix(n, n) if legs[0][1] is not None else None
    for i, (res, grad, _) in enumerate(legs):
        base = i // 2
        joint = base + i % 2
        for k in range(5):
            if k == 4:
                row = 4 * m + i
            elif joint in (0, m):
                if k < 2:
                    continue
                row = (0 if not joint else 4 * m - 2) + k - 2
            else:
                row = 4 * joint - 2 + k
            sign = -1 if (i % 2 == 0 and k < 2) else 1
            F[row, 0] += sign * res[k]
            if J is not None:
                for j in range(5):
                    col = 6 * base + j + (i % 2 if j == 4 else 0)
                    J[row, col] += sign * grad[k][j]
    ensure(all(x.is_finite() for x in F.entries()), "nonfinite residuals")
    if J is not None:
        ensure(
            all(J[k, j].is_finite() for k in range(n) for j in range(n)), "nonfinite Jacobian"
        )
    return F, J


def integrate(nodes, energy, mode, cfg, workers, pad=ZERO, full_arb=False):
    m = len(nodes)
    args = [prepare(nodes[i // 2], energy, i, m, mode, cfg, pad) for i in range(2 * m)]
    if full_arb:
        ensure(mode == "proof", "full Arb is validation only")
        # At a true joint D=0. Require D' < 0 through any final
        # suffix of possible rest, then test motion at every inner joint.
        strict = []
        for line, src, start in args:
            fields = line.split()
            fields[0] = "arb"
            fields[5] = "1"
            strict.append((" ".join(fields), src, start))
        args = strict
    with ThreadPoolExecutor(workers) as pool:
        legs = []
        for i, (a, r) in enumerate(
            zip(args, pool.map(invoke, [a[0] for a in args]), strict=True)
        ):
            if full_arb and 0 < i < 2 * m - 1:
                ensure(
                    any(not unpack(z).contains(0) for z in r.splitlines()[13:17]),
                    "possible interior brake",
                )
            legs.append(decode(mode, a, r))
    return (*system(legs, m), [a[2] for a in legs])


def initial(record):
    ensure(record.get("status") == "numerical", "expected a numerical candidate")
    ensure(
        isinstance(record["masses"], list)
        and len(record["masses"]) == 3
        and all(number(m) == 1 for m in record["masses"])
        and number(record.get("G", 1)) == 1,
        "unit masses required",
    )
    ensure(
        type(record["m"]) is int
        and isinstance(record["arcs"], list)
        and len(record["arcs"]) == record["m"]
        and 1 <= record["m"] <= 512,
        "invalid chain",
    )
    for key in ("q0", "q_stop", "velocities_at_both"):
        pairs = record[key]
        ensure(isinstance(pairs, list) and len(pairs) == 3, "require three labelled bodies")
        for row in pairs:
            ensure(isinstance(row, list) and len(row) == 2, "two coordinates per body")
            for val in row:
                z = number(val)
                if key == "velocities_at_both":
                    ensure(z == 0, "brake velocity")
    ensure(number(record["T"]) > 0 and number(record["Ts"]) > 0, "nonpositive period")
    if "syzygy" in record:
        word = record["syzygy"]
        ensure(
            isinstance(word, str) and word and not set(word) - set("123"),
            "invalid sampled word",
        )
    e = number(record["energy"]).mid()
    x = [[number(z).mid() for z in row] for row in record["arcs"]]
    ensure(
        e.is_finite()
        and e < 0
        and all(
            len(row) == 6 and all(z.is_finite() for z in row) and min(row[4:]) > 0 for row in x
        ),
        "invalid input",
    )
    return x, e


def unspan(pair):
    return read(pair[0]).union(read(pair[1]))


def invariant(nodes, energy, radius):
    period = sum(((p[4] + p[5]) * 2 for p in nodes), ZERO) + A(0, radius * 4 * len(nodes))
    scale = -energy
    return period, period * scale * scale.sqrt()


def enclose(nodes, energy, config, exponent, workers, full_arb=False, balanced=True):
    radius = A((1, -exponent))
    ensure(all(r[4] > radius and r[5] > radius for r in nodes), "nonpositive leg")
    F, J, flights = integrate(nodes, energy, "proof", config, workers, radius, full_arb)
    if J.nrows() > 512:
        from banded import residual as sparse_residual

        delta, eps = sparse_residual(J, F)
        ensure(eps + delta * radius < radius, "long-chain contraction failed")
    else:
        C = J.mid().inv().mid()
        R = C * J
        for k in range(R.nrows()):
            R[k, k] -= 1
        delta = max(sum((t.abs_upper() for t in row), ZERO).upper() for row in R.tolist())
        ensure(all(a.is_finite() for a in R.entries()), "nonfinite inverse product")
        residual = C * F
        eps = magnitude(residual.entries())
    weight_data = {}
    contraction = "uniform"
    if eps + delta * radius < radius:
        post = (eps / (1 - delta)).upper()
    else:
        # Work in a weighted sup norm. The computed positive vector
        # proposes the weights. Only outward comparisons accept them.
        size = R.nrows()
        positive = Matrix(size, size, [a.abs_upper() for a in R.entries()])
        defect = Matrix(size, 1, [a.abs_upper() for a in residual.entries()])
        system_matrix = -positive
        for j in range(size):
            system_matrix[j, j] += 1
        slack = A((1, -exponent - 80))
        rhs = Matrix(size, 1, [a * A(17) / 16 + slack for a in defect.entries()])
        w = system_matrix.mid().solve(rhs.mid()).mid()
        ensure(
            all(a > 0 and a < radius for a in w.entries()),
            f"weight failed: delta {float(delta)} eps/r {float(eps / radius)}",
        )
        movement = positive * w
        ensure(
            all(
                (d + v.upper()) < b
                for d, v, b in zip(
                    defect.entries(), movement.entries(), w.entries(), strict=True
                )
            ),
            "weighted inclusion failed",
        )
        delta = max(
            (a.upper() / b).upper()
            for a, b in zip(movement.entries(), w.entries(), strict=True)
        )
        ensure(delta < 1, "weighted derivative")
        post = magnitude(w.entries())
        contraction = "weighted"
        weight_data = dict(
            weights=[
                [dy(b), dy(d), dy(a.upper())]
                for b, d, a in zip(
                    w.entries(), defect.entries(), movement.entries(), strict=True
                )
            ]
        )

    period, ts = invariant(nodes, energy, post)
    ensure(post < radius and period > 0 and ts > 0, "invalid period or posterior")
    from linear import trace_bounds

    jac = [a.pop("_tangent") for a in flights]
    positions = [a.pop("_position") for a in flights]
    t, u = trace_bounds(jac, positions, balanced)
    ensure(t.is_finite() and u.is_finite(), "trace is not finite")
    stability = dict(
        order="balanced" if balanced else "sequential",
        trace=span(t),
        trace_square=span(u),
        result="linearly_unstable"
        if t.abs_lower() > 8 or u.abs_lower() > 8
        else "inconclusive",
    )
    return dict(
        **weight_data,
        norm=contraction,
        stability=stability,
        format="trisolaris.arb-chain.v1",
        status="local_inclusion",
        energy=dy(energy),
        center=[[dy(x) for x in row] for row in nodes],
        radius_exponent=exponent,
        profile=list(config),
        post_radius=dy(post),
        precision=ctx.prec,
        delta_upper=dy(delta),
        defect_upper=dy(eps),
        T=span(period),
        T_star=span(ts),
        legs=flights,
    )


def from_archive(obj, bits=240):
    ensure(obj["levels"][-1]["bits"] == 392, "unexpected archive")
    y = obj["levels"][-1]["adjusted"]
    return [[A((a, -392)).mid() for a in row] for row in y], A((obj["base"]["E"], -197))


def identify(proof, original):
    second = read(proof["post_radius"])
    base = original["base"]
    ensure(read(proof["energy"]) == A((base["E"], -197)), "different energy")
    radius = A((original["radius"], -197))
    error = max(
        (abs(read(z) - A((v, -197))) + second).upper()
        for x, y in zip(proof["center"], base["X"], strict=True)
        for z, v in zip(x, y, strict=True)
    )
    ensure(error < radius, "outside original uniqueness box")
    return dict(maximum_upper=dy(error), radius=dy(radius), strict=True)


def write(path, obj):
    with path.open("x") as f:
        json.dump(obj, f, indent=2, allow_nan=False)
        f.write("\n")


def polish(nodes, energy, workers, deep=False, report=None):
    """Produce a candidate for the proof, with no trust in convergence."""
    original = [row[:] for row in nodes]
    X = [row[:] for row in nodes]
    inv = None
    norm = math.inf
    for j in range(8):
        if j == 0:
            settings = (170, 36, 28, 0.108) if not deep else (219, 48, 35, 0.105)
            mode = "linear"
        elif j == 1 and not deep:
            # Use a short tangent evaluation to refresh a derivative at
            # the corrected nodes, before spending time on residual digits.
            settings = (170, 41, 31, 0.105)
            mode = "linear" if norm > 1.0e-11 else "shoot"
        elif j == 1:
            settings = (227, 55, 30, 0.099)
            mode = "shoot"
        elif j == 2 and (deep or norm > 1.0e-12):
            settings = (229, 64, 42, 0.089)
            mode = "linear"
        else:
            settings = (294, 80, 40, 0.085) if deep else (232, 63, 38, 0.09)
            mode = "shoot"
        f, g, _ = integrate(X, energy, mode, settings, workers)
        if g is not None:
            inv = g.mid().inv().mid()
        shift = inv * f
        norm = float(magnitude(shift.entries()))
        ensure(norm < 2e-5, "centre correction left neighbourhood")
        for i, v in enumerate(shift.entries()):
            X[i // 6][i % 6] = (X[i // 6][i % 6] - v).mid()
        if report:
            report(j, mode, norm, float(magnitude(inv.entries())))
        if j >= 2 and norm < (1.0e-52 if deep else 1.0e-40):
            break
    ensure(norm < (1.0e-47 if deep else 1.0e-35), "centre not resolved")
    ensure(
        magnitude(
            x - y for a, b in zip(X, original, strict=True) for x, y in zip(a, b, strict=True)
        )
        < A("1e-6"),
        "large total correction",
    )
    return X
