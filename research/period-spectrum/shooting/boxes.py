"""Postprocess point and parameter enclosures from the shooting solver."""
from fractions import Fraction as Q
from rational import Interval as Box, multiply, norm, require
import math

KEYS = set(
    "delta defect inner outer spin remote order peak slope sin cos binding U0 U1 left right period".split()
)
KEYS.update(f"{key}{i}" for key in ("z", "res") for i in range(4))
KEYS.update(f"{key}{i}{j}" for key in ("C", "J") for i in range(4) for j in range(4))
SCALE = 10**32


def check_args(p, n, steps, power):
    require(all(type(t) is int for t in (p, n, steps, power)), "integer parameters required")
    require(
        8 <= p <= 100000 and n != 0 and 8 * abs(n) <= p and math.gcd(p, n) == 1, "winding pair"
    )
    require(20 <= steps <= 512 and 48 <= power < 148, "profile")


def atan_inverse(m):
    vals = [Q((-1) ** j, m ** (2 * j + 1) * (2 * j + 1)) for j in range(53)]
    return Box(sum(vals[:-1]), sum(vals))


# Alternating arctangent bounds and the Machin identity.
PI = 16 * atan_inverse(5) - 4 * atan_inverse(239)


def rounded(x, scale=SCALE):
    return [math.floor(x.lo * scale), math.ceil(x.hi * scale)]


def dec(q, places=16, up=False):
    base = 10**places
    k = math.ceil(q * base) if up else math.floor(q * base)
    w, s = divmod(abs(k), base)
    return ("-" if k < 0 else "") + str(w) + "." + str(s).zfill(places)


def pair(x, places=16):
    return [dec(x.lo, places), dec(x.hi, places, True)]


def parse(raw, inputs):
    check_args(*inputs)
    lines = raw.splitlines()
    require(len(lines) == len(KEYS) + 2 and lines[-1] == "success", "incomplete")
    require(
        lines[0].split() == ["quarter", "1", *map(str, inputs), "224", "22"], "different input"
    )
    out = {}
    for line in lines[1:-1]:
        key, *numbers = line.split()
        require(key in KEYS and key not in out and len(numbers) == 4, "invalid field")
        require(all(1 <= len(v) <= 208 for v in numbers), "bad integer")
        m, e, r, s = [int(v, 16) for v in numbers]
        require(abs(e) < 4096 and abs(s) < 4096 and r >= 0, "bad dyadic")
        mid, rad = m * Q(2) ** e, r * Q(2) ** s
        out[key] = Box(mid - rad, mid + rad)
    require(out.keys() == KEYS, "missing field")
    return out


def intersection(x, y):
    require(x.overlaps(y), "disjoint intervals")
    return Box(max(x.lo, y.lo), min(x.hi, y.hi))


def inspect(raw, inputs):
    p, n, steps, power = inputs
    a = parse(raw, inputs)

    def matrix(k):
        return [[a[f"{k}{i}{j}"] for j in range(4)] for i in range(4)]

    C = matrix("C")
    require(all(x.lo == x.hi for row in C for x in row), "inverse must be a point")
    J = multiply(C, matrix("J"))
    for i in range(4):
        J[i][i] -= 1
    delta = norm(J)
    defect = norm(multiply(C, [[a[f"res{j}"]] for j in range(4)]))
    radius = Q(1, 2**power)
    require(
        delta + defect / radius < 1 and a["delta"].hi + a["defect"].hi / radius < 1,
        "strict inclusion",
    )
    posterior = defect / (1 - delta)
    center = [a[f"z{j}"] for j in range(4)]
    require(all(z.lo == z.hi for z in center), "non-point centre")
    v, w, e, t = [z + Box(-radius, radius) for z in center]
    require(v.lo > 0 and (w * n).lo > 0 and 0 < e.lo <= e.hi < 1 and t.lo > 0, "launch branch")
    require(
        all(
            a[k].lo > 0 for k in ("inner", "outer", "spin", "remote", "order", "peak", "slope")
        ),
        "guard",
    )
    require(
        a["cos"].lo > 0
        and (a["sin"] * n).lo > 0
        and (a["cos"].square() + a["sin"].square()).contains(1),
        "orientation",
    )
    U = intersection(a["U0"], 1 + e / (1 + e / 2) + e / (1 - e / 2))
    E = intersection(a["binding"], U - v.square() / 2 - 2 * w.square() / (e.square() * 3))
    require(E.lo > 0 and a["U1"].lo > 0, "energy")
    left = intersection(a["left"], 2 * E / U - 1)
    right = intersection(a["right"], 2 * E / a["U1"] - 1)
    require((left * right).hi < 0, "virial endpoints")
    k = Box(max(left.abs_lower(), right.abs_lower()), max(left.abs_upper(), right.abs_upper()))
    period = intersection(a["period"], t * (4 * (p - n)) * E * E.sqrt() / Box(2).sqrt())
    require(0 < k.lo and k.hi < 1 and period.lo > 0, "physical scales")
    oscillation = Box((a["U1"] - U).abs_lower(), (a["U1"] - U).abs_upper()) / E
    return dict(
        center=[x.lo for x in center],
        radius=radius,
        posterior=posterior,
        thickness=k,
        period=period,
        oscillation=oscillation,
        ratio=k * Q(p * p, n * n),
        bind=E,
        clearance=min(a["inner"].lo, a["outer"].lo) * E.lo,
        delta=delta,
        defect=defect,
        scaled_order=a["order"].lo,
    )



EXP = 8
CUTS = 48
RADII = [Q(1, 8192), Q(1, 32), Q(1, 32), Q(1, 2048)]


def verify(raw):
    header, *lines, stop = raw.splitlines()
    require(header == f"slab 1 {EXP} {CUTS}" and stop == "success", "slab header")
    fields = set("large clear inner outer relative lift".split())
    fields.update(f"{k}{i}" for k in "frq" for i in range(4))
    fields.update(f"{k}{i}{j}" for k in "CJ" for i in range(4) for j in range(4))
    data = {}
    for s in lines:
        key, *parts = s.split()
        require(key in fields and key not in data and len(parts) == 4, "invalid record")
        m, e, r, f = map(lambda t: int(t, 16), parts)
        require(max(abs(e), abs(f)) < 4096 and r >= 0, "bad ball")
        x, y = m * Q(2) ** e, r * Q(2) ** f
        data[key] = Box(x - y, x + y)
    require(set(data) == fields, "incomplete table")

    def mat(key):
        return [[data[f"{key}{i}{j}"] for j in range(4)] for i in range(4)]

    C = mat("C")
    require(all(v.lo == v.hi for row in C for v in row), "preconditioner width")
    J = multiply(C, mat("J"))
    f = multiply(C, [[data[f"f{i}"]] for i in range(4)])
    ratios = []
    for i, r in enumerate(RADII):
        rad = data[f"r{i}"]
        require(rad.lo == rad.hi == r, "wrong radius")
        bound = f[i][0].abs_upper() + sum(
            (J[i][j] - int(i == j)).abs_upper() * RADII[j] for j in range(4)
        )
        require(bound < r and data[f"q{i}"].hi < 1, "failed parameter box")
        ratios.append(bound / r)
    for name in "clear inner outer relative lift".split():
        require(data[name].lo > 0, "geometric guard")
    require(Q(2, 3) * Q(1, 2**EXP) ** 2 < Q(23, 1024) ** 3, "uncovered curve")
    # B>0 follows from the initial pair potential >=1 and this kinetic bound.
    kinetic = (1 + RADII[0]) ** 2 / 2 + Q(23, 1024) * (1 + RADII[1]) ** 2 / (1 - RADII[2]) ** 2
    require(kinetic < 1, "unresolved energy")
    require(
        data["clear"].lo > Q(979, 1000) and data["large"].hi < Q(1021, 1000), "radial bounds"
    )
    return ratios


def link(p, n, t):
    r = Q(n, p)
    require(0 < abs(r) <= Q(1, 2**EXP), "outside interval")
    v, w, e, h = [Box(c - t["radius"], c + t["radius"]) for c in t["center"]]
    require((v - 1).abs_upper() < RADII[0], "inner velocity")
    require((w / r - 1).abs_upper() < RADII[1], "outer velocity")
    cube = Q(2, 3) * r * r
    require(
        (1 - RADII[2]) ** 3 * cube < e.lo**3 <= e.hi**3 < (1 + RADII[2]) ** 3 * cube,
        "length scale",
    )
    require((h - PI / (2 * (1 - r))).abs_upper() < RADII[3], "flight clock")
