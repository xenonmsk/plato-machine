"""Canonical four-dimensional section at zero angular momentum."""

import hashlib
import json
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

from flint import arb as B
from flint import arb_series as P
from flint import ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "arb_jet"))
from audit import polarize  # noqa: E402
from transport import RAYS, dyadic, outward, ray, require  # noqa: E402

sys.path.insert(0, str(HERE.parent / "arb_mass"))
from prove import inspect, unique  # noqa: E402


def configure():
    ctx.prec = 552
    ctx.cap = 4


def frac(q):
    q = Q(q)
    return B(q.numerator) / q.denominator


def box(bounds):
    lo, hi = map(Q, bounds)
    require(lo <= hi, "reversed interval")
    return frac(lo).union(frac(hi))


def decode(receipt):
    r = receipt["arithmetic"]
    m = [box(t) for t in r["mass_box"]]
    x, y, t = [box(r["root_box"][s]) for s in ("x", "y", "half")]
    return x, y, t, m


def potential(x, y, m):
    a, b, c = m
    return (
        a * b
        + a * c / ((x + frac("1/2")) ** 2 + y * y).sqrt()
        + b * c / ((x - frac("1/2")) ** 2 + y * y).sqrt()
    )


def velocity(p, m):
    a, b, c = m
    return [p[i] / (a if i < 2 else b) + (p[i % 2] + p[2 + i % 2]) / c for i in range(4)]


def momentum(v, m):
    a, b, c = m
    return [
        (a if i < 2 else b) * (v[i] - (a * v[i % 2] + b * v[2 + i % 2]) / (a + b + c))
        for i in range(4)
    ]


def dot(x, y):
    return sum((a * b for a, b in zip(x, y, strict=True)), P([]))


def launch(data, key):
    X, Y, dt, m = data
    x, y, p, q = [P([v, B(n) / 256]) for v, n in zip((X, Y, 0, 0), ray(*key), strict=True)]
    e = potential(X, Y, m)
    f = potential(x, y, m)
    u = (x - frac("1/2")) * p + y * q
    v = (x - frac("1/2")) * q - y * p
    cov = [u, v, -p - u, -q - v]
    vel = velocity(cov, m)
    d = f * f - 2 * e * dot(cov, vel)
    require(d[0] > 0, "branch")
    length = (f + d.sqrt()) / (2 * e)
    s = [(-frac("1/2") - x) * length, -y * length, (frac("1/2") - x) * length, -y * length] + [
        z / length for z in vel
    ]
    rows = [[v[k] for v in s] for k in range(4)]
    rows[0] = [-frac("1/2") - X, -Y, frac("1/2") - X, -Y, *([B(0)] * 4)]
    return rows


def request(data, key, profile):
    scale = 2**535
    rows = launch(data, key)
    fields = [*profile, scale]
    for z in [*data[3], data[2], *(v for row in rows for v in row)]:
        fields.extend(outward(z, scale))
    return " ".join(map(str, fields)) + "\n"


def fly(data, key, profile):
    raw = request(data, key, profile)
    result = subprocess.run(
        [HERE / "build/transport"], input=raw, text=True, capture_output=True
    )
    require(result.returncode == 0, result.stderr[-512:])
    n, d, *lines = result.stdout.splitlines()
    a, r = dyadic(d)
    require(a > r and len(lines) == 32 and int(n) > 0, "flight unresolved")
    return dict(
        key=key,
        steps=int(n),
        minimum_distance=str(a - r),
        request=hashlib.sha256(raw.encode()).hexdigest(),
        coefficients=lines,
    )


def read_flow(record):
    values = []
    for d in record["coefficients"]:
        a, r = dyadic(d)
        values.append(frac(a - r).union(frac(a + r)))
    return [P(values[k::8]) for k in range(8)]


def load(p):
    proof = json.loads(Path(p).read_bytes(), object_pairs_hook=unique)
    inspect(HERE.parent / "arb_mass/examples/inputs" / p.name, proof)
    return proof


def force(x, y, dx, dy):
    d = x * x + y * y
    r = 1 / (d * d.sqrt())
    weight = 3 * (x * dx + y * dy) / d
    return [x * r, y * r], [(dx - x * weight) * r, (dy - y * weight) * r]


def acceleration(q, u, m):
    a, b, c = m

    def dif(z):
        return [[z[0], z[1]], [z[2], z[3]], [z[0] - z[2], z[1] - z[3]]]

    def total(lft, r, s):
        return [-(a + c) * lft[i] - b * (r[i] + s[i]) for i in (0, 1)] + [
            -(b + c) * r[i] - a * (lft[i] - s[i]) for i in (0, 1)
        ]

    terms = [force(*v, *w) for v, w in zip(dif(q), dif(u), strict=True)]
    return [total(*t) for t in zip(*terms, strict=True)]


def position_potential(q, m):
    a, b, c = m

    def inv(x, y):
        return 1 / (x * x + y * y).sqrt()

    return a * c * inv(*q[:2]) + b * c * inv(*q[2:]) + a * b * inv(q[0] - q[2], q[1] - q[3])


def integrals(q, v, e, m):
    p = momentum(v, m)
    angular = dot([-q[1], q[0], -q[3], q[2]], p)
    energy = dot(v, p) / 2 - position_potential(q, m) + e
    for s in angular, energy:
        require(
            s.prec >= 4 and all(s[i].is_finite() and s[i].contains(0) for i in range(4)),
            "conserved quantity failed",
        )


def event(data, record):
    x, y, dt, m = data
    e = potential(x, y, m)
    s = read_flow(record)
    q, v = s[:4], s[4:]
    require(all(t[0].contains(0) for t in v), "arrival velocity")
    integrals(q, v, e, m)
    # The enclosed periodic solution has exactly zero velocities at the brake.
    v = [P([0, t[1], t[2], t[3]]) for t in v]
    a, j = acceleration(q, v, m)
    _, snap = acceleration(q, a, m)
    slope = dot(q, momentum(a, m))[0]
    require(slope < 0 and slope.overlaps(-e), "dilation derivative")

    def shifted(h):
        pos = [
            z + b * h + c * h * h / 2 + f * h**3 / 6
            for z, b, c, f in zip(q, v, a, j, strict=True)
        ]
        vel = [
            z + b * h + c * h * h / 2 + f * h**3 / 6
            for z, b, c, f in zip(v, a, j, snap, strict=True)
        ]
        return pos, vel

    h = P([])
    for n in range(1, 4):
        r, u = shifted(h)
        delta = -dot(r, momentum(u, m))[n] / slope
        h += P([0] * n + [delta])
    r, u = shifted(h)
    p = momentum(u, m)
    require(all(dot(r, p)[i].contains(0) for i in range(4)), "event correction")
    integrals(r, u, e, m)
    dx, dy = r[2] - r[0], r[3] - r[1]
    a, b = r[0] + r[2], r[1] + r[3]
    c, d = p[0] + p[2], p[1] + p[3]
    length = dx * dx + dy * dy
    require(length[0] > 0, "collapsed edge")
    out = [
        -(dx * a + dy * b) / (2 * length),
        (dy * a - dx * b) / (2 * length),
        -(dx * c + dy * d),
        dy * c - dx * d,
    ]
    return [[p[j] * 256 for j in range(4)] for p in out]


def half_map(data, records):
    require(len(records) == 20, "incomplete set of rays")
    values = {tuple(r["key"]): event(data, r) for r in records}
    require(set(values) == set(RAYS), "unknown or duplicate direction")
    result = [polarize({key: rows[o] for key, rows in values.items()}) for o in range(4)]
    for t in result:
        del t[()]
    return result


def recentered(proof):
    # For a zero p of the shooting equations, p = p0 - C F(p0) + E
    # with ||E||_infty <= ||I-C DF||_infty times the original radius.
    from prove import parse
    from rational import Interval as Bounds

    counts, balls = parse(proof["output"])
    idx = [j for j in range(4) if j != counts["omitted"]]
    h = Q(1, 1 << proof["parameters"][3])
    error = h * Q(proof["arithmetic"]["contraction"])
    root = []
    for i, name in enumerate(("x", "y", "half")):
        value = balls[name]
        for j, k in enumerate(idx):
            value -= balls[f"C{i}{j}"] * balls[f"v{k}"]
        value += Bounds(-error, error)
        lo, hi = map(Q, proof["arithmetic"]["root_box"][name])
        require(lo < value.lo <= value.hi < hi, "sharper box not interior")
        root.append(box((value.lo, value.hi)))
    return (*root, decode(proof)[3])
