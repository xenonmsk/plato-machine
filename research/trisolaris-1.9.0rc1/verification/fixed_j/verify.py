"""Check the fixed-mass zero-angular-momentum experiments."""

import argparse
import json
import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "annuli"))
from audit import PI, Box, inspect, multiply, pair, require  # noqa: E402

AXES = range(3)
LIMIT = Q(13, 80)
WEIGHT = (Q(1), Q(13, 2), Q(9, 4))
RAD = (Q(1, 2000), Q(1, 50), Q(1, 200))
WIDE = (Box(Q(299, 300), Q(301, 300)), Box(Q(3, 4), Q(5, 4)), Box(Q(3, 2), Q(79, 50)))


def vec(a, p, n=3):
    return [a[f"{p}{i}"] for i in range(n)]


def mat(a, p):
    return [[a[f"{p}{i}{j}"] for j in AXES] for i in AXES]


def apply(M, x):
    return [r[0] for r in multiply(M, [[v] for v in x])]


def read(key, text):
    first, *middle, last = text.splitlines()
    require(
        first == "fixed 1 " + " ".join(map(str, key)) and last == "complete", "wrong receipt"
    )
    keys = set("xside yside spin outer lift clear phi shape".split())
    keys.update(f"{p}{i}" for p in ("FM" if key[0] == "wide" else "FMzf") for i in AXES)
    keys.update(f"A{i}" for i in range(4))
    keys.update(f"{p}{i}{j}" for p in "CD" for i in AXES for j in AXES)
    a = {}
    for line in middle:
        name, *row = line.split()
        require(name in keys and len(row) == 4, "entry")
        keys.remove(name)
        m, e, b, f = [int(x, 16) for x in row]
        require(max(abs(e), abs(f)) < 4096 and b >= 0, "dyadic")
        c, r = m * Q(2) ** e, b * Q(2) ** f
        a[name] = Box(c - r, c + r)
    require(not keys, "missing key")
    require(
        all(a[x].lo > 0 for x in "xside yside spin outer lift clear shape".split()),
        "wrong branch",
    )
    return a


def inverse(a):
    C = mat(a, "C")
    require(all(c.lo == c.hi for row in C for c in row), "point inverse")
    L = multiply(C, mat(a, "D"))
    return C, [[int(i == j) - L[i][j] for j in AXES] for i in AXES]


def rows(L, w):
    return [sum(L[i][j].abs_upper() * w[j] for j in AXES) / w[i] for i in AXES]


BANDS = 24
MASSES = tuple(
    map(
        Q,
        [
            "1/1000",
            "1/100",
            "1/64",
            "1/32",
            "1/16",
            "1/10",
            "1/8",
            "7/50",
            "9/64",
            "1/7",
            "13/80",
        ],
    )
)
BASE = Q(1, 8)
WIDTHS = (6, 12, 18, 24, 30, 36)
EDGES = tuple(BASE + s * Q(1, 10**k) for k in WIDTHS for s in (-1, 1))


def point_key(m):
    require(
        0 < m <= LIMIT and m.denominator < 10**48,
        "fixed mass in (0,13/80] required with denominator below 10^48",
    )
    return (
        ("point", m.numerator, m.denominator, 224, 142)
        if abs(m - BASE) < Q(1, 10**28)
        else ("point", m.numerator, m.denominator, 96, 114)
    )


def keys():
    yield ("wide",)
    for i in range(BANDS):
        yield ("band", i, BANDS)
    for m in MASSES + EDGES:
        yield point_key(m)


def run(key):
    return subprocess.run(
        [HERE / "build/inverse", *map(str, key)], capture_output=True, text=True, check=True
    ).stdout


def verify(key, text):
    a = read(key, text)
    C, L = inverse(a)
    if key[0] == "wide":
        contraction = max(rows(L, WEIGHT))
        require(contraction < Q(86, 100), "global uniqueness unresolved")
        return dict(contraction=contraction)
    if key[0] == "band":
        _, k, n = key
        rad = LIMIT / (2 * n)
        m = (2 * k + 1) * rad
        size = RAD
    else:
        _, num, den, _, power = key
        m = Q(num, den)
        size = (Q(2) ** (-power),) * 3
        rad = Q(0)
    domain = Box(m - rad, m + rad)
    center = vec(a, "z")
    require(all(x.lo == x.hi for x in center), "inexact expansion centre")
    cube = [x + Box(-r, r) for x, r in zip(center, size, strict=True)]
    require(
        all(w.lo < x.lo <= x.hi < w.hi for x, w in zip(cube, WIDE, strict=True)),
        "outside uniqueness box",
    )
    f0 = apply(C, vec(a, "f"))
    fm = apply(C, vec(a, "M"))
    q = rows(L, size)
    terms = [q[i] + (f0[i].abs_upper() + rad * fm[i].abs_upper()) / size[i] for i in AXES]
    require(max(terms) < 1, "contraction failed")
    # Implicit derivatives of the unique root throughout this parameter band.
    slope = DERIVATIVE
    bounds = [
        fm[i].abs_upper() + sum(slope[j] * L[i][j].abs_upper() for j in AXES) for i in AXES
    ]
    require(all(x < y for x, y in zip(bounds, slope, strict=True)), "implicit derivative")
    xdot = [Box(-w, w) for w in slope]
    for _ in range(3):
        xdot = [z - y for z, y in zip(apply(L, xdot), fm, strict=True)]
    ds = a["A3"] + sum(a[f"A{i}"] * xdot[i] for i in AXES)
    rate = 3 * a["shape"] + domain * ds
    require(rate.lo > 0, "non-monotone rotation")
    return dict(contraction=max(terms), rate=rate, cube=cube)


def neighbors(span):
    """Unimodular gap around a closed interval, using accelerated mediants."""
    require(0 < span.lo <= span.hi < 1, "rotation outside (0,1)")
    a, b, c, d = 0, 1, 1, 1
    while True:
        middle = Q(a + c, b + d)
        if middle < span.lo:
            steps = math.ceil((span.lo * b - a) / (c - span.lo * d)) - 1
            a += steps * c
            b += steps * d
        elif middle > span.hi:
            steps = math.ceil((c - span.hi * d) / (span.hi * b - a)) - 1
            c += steps * a
            d += steps * b
        else:
            break
    require(
        Q(a, b) < span.lo <= span.hi < Q(c, d) and b * c - a * d == 1,
        "not a strict unimodular gap",
    )
    return (Q(a, b), Q(c, d))


def minimum(left, right):
    return left.denominator + right.denominator


RADII = [Q(i, 65536) for i in (214, 1830, 3280, 350)]


def bridge(m, ratio, v, w, eps, h):
    V, W, M, T = RADII
    E = eps * eps * eps / ((2 / (2 + m)) * ratio.square())
    return (
        ratio.hi <= Q(1, 48)
        and (v - 1).abs_upper() < V
        and (-w / ratio - 1).abs_upper() < W
        and (1 - M) ** 3 < E.lo <= E.hi < (1 + M) ** 3
        and (h - PI / (2 * (1 + ratio))).abs_upper() < T
    )


def slope(key, text):
    data = verify(key, text)
    a = read(key, text)
    m = Q(key[1], key[2])
    rotation = -a["phi"] * 2 / PI
    require(rotation.lo > 0 and rotation.hi < Q(1, 20), "angle")
    v, q, h = data["cube"]
    eps = q * (8 * m * m / (2 + m))
    w = -2 * m * q * eps * v
    energy = (
        1
        + m * eps / (1 - eps / 2)
        + m * eps / (1 + eps / 2)
        - v.square() / 2
        - 2 * m / (2 + m) * (2 * m * q * v).square()
    )
    step = h * 4 * energy * (energy / 2).sqrt()
    require(step.lo > 1, "return-unit bound")
    lo, hi = neighbors(rotation)
    ratio = rotation / (1 - rotation)
    inner_lo, inner_hi = neighbors(ratio)
    a0 = m / (2 + m)
    x = [-a0 * eps.inverse() - Q(1, 2), -a0 * eps.inverse() + Q(1, 2), (1 - a0) * eps.inverse()]
    vy = [-a0 * w / eps - v / 2, -a0 * w / eps + v / 2, (1 - a0) * w / eps]
    result = dict(
        mass=str(m),
        rho=pair(rotation, 53),
        absolute_ratio=pair(ratio, 53),
        covered_by_hierarchy=bridge(m, ratio, v, w, eps, h),
        x=[pair(xi * energy, 31) for xi in x],
        vy=[pair(vi * (Box(2) / energy).sqrt(), 31) for vi in vy],
        normalized_unit=pair(step, 30),
        rho_gap=[str(lo), str(hi)],
        ratio_gap=[str(inner_lo), str(inner_hi)],
        excluded_inner_winding_through=minimum(inner_lo, inner_hi) - 1,
        excluded_relative_winding_through=minimum(lo, hi) - 1,
        excluded_physical_time_through=math.ceil(minimum(lo, hi) * step.lo) - 1,
    )
    return result, rotation


DERIVATIVE = (Q(1, 5), Q(1), Q(2))


def window(base_cube, left, right, width):
    """Find the shortest actual periodic return over a continuous mass tolerance."""
    span = Box(left.lo, right.hi)
    a, b = neighbors(span)
    d = minimum(a, b)
    k = a.numerator + b.numerator
    require(left.hi < Q(k, d) < right.lo, "mass interval endpoints inconclusive")
    require(math.gcd(k, d) == 1 and span.hi < Q(1, 49), "frequency witness")
    # Mean-value continuation of the launch across the entire mass interval.
    m = Box(BASE - width, BASE + width)
    v, q, h = [
        x + Box(-width * t, width * t) for x, t in zip(base_cube, DERIVATIVE, strict=True)
    ]
    eps = q * 8 * m.square() / (2 + m)
    speed = 2 * m * q * v
    binding = (
        1
        + m * eps / (1 - eps / 2)
        + m * eps / (1 + eps / 2)
        - v.square() / 2
        - 2 * m / (2 + m) * speed.square()
    )
    step = h * 4 * binding * (binding / 2).sqrt()
    require(d * step.hi < (d + 1) * step.lo, "physical ordering not separated")
    require((v - 1).abs_upper() < RADII[0], "v branch")
    # The scale and time tests use the correlated narrow ranges of rho and m.
    y = span / (1 - span)
    V, W, M, T = RADII
    scaled = eps * eps * eps * (2 + m) / (2 * y.square())
    require(
        (speed * eps / y - 1).abs_upper() < W
        and (1 - M) ** 3 < scaled.lo <= scaled.hi < (1 + M) ** 3
        and (h - PI / (2 * (1 + y))).abs_upper() < T,
        "outside prior family",
    )
    return dict(
        halfwidth=str(width),
        rho_gap=[str(a), str(b)],
        rho_witness=str(Q(k, d)),
        least_relative_denominator=d,
        windings=[d - k, -k, -k],
        shortest_period=pair(d * step, 15),
        next_possible_period_lower=pair((d + 1) * step, 15)[0],
    )


def threshold():
    """Identify the unique edge of the prior angular-frequency window."""
    row = json.loads((HERE.parent / "hierarchy/sample/zero.json").read_bytes())[0]
    t = inspect(row["receipt"], (48, -1, 80, 112), zero=True)
    rad = t["posterior"]
    v, w, eps, h = [Box(z - rad, z + rad) for z in t["center"]]
    alpha = v * eps.square() / (-4 * w)
    m = 2 * alpha / (1 - alpha)
    E = eps * eps * eps / ((1 - alpha) * Q(1, 48**2))
    V, W, M, T = RADII
    require(
        (v - 1).abs_upper() < V
        and (-48 * w - 1).abs_upper() < W
        and (1 - M) ** 3 < E.lo <= E.hi < (1 + M) ** 3
        and (h - PI * Q(24, 49)).abs_upper() < T,
        "edge outside old domain",
    )
    require(Q(9, 64) < m.lo <= m.hi < Q(1, 7), "edge location")
    require(pair(m, 28) == row["orbit"]["mass"], "edge mass discrepancy")
    return pair(m, 28)


def bridge_prior():
    """Every candidate with J=0 in the earlier domain is inside the new box."""
    V, W, M, T = RADII
    require(
        V < Q(1, 300)
        and (1 - W) ** 2 / (1 + V) ** 2 / (1 + M) ** 3 > WIDE[1].lo
        and (1 + W) ** 2 / (1 - V) ** 2 / (1 - M) ** 3 < WIDE[1].hi
        and PI.lo / 2 * 48 / 49 - T > WIDE[2].lo
        and PI.hi / 2 + T < WIDE[2].hi,
        "old domain not covered",
    )
    require(
        ((1 + V) * (1 + M) ** 2 / (4 * (1 - W))) ** 3 < 48 * LIMIT**3 / (4 * (2 + LIMIT)),
        "large masses not excluded",
    )


def audit(raw):
    bridge_prior()
    cases = dict(zip(keys(), raw, strict=True))
    broad = verify(("wide",), cases["wide",])
    bands = []
    for j in range(BANDS):
        key = ("band", j, BANDS)
        rec = verify(key, cases[key])
        a = read(key, cases[key])
        scale = Box(j * LIMIT / BANDS, (j + 1) * LIMIT / BANDS)
        derivative = (2 * rec["rate"]) / (
            PI * (1 + (scale * scale.square() * a["shape"]).square())
        )
        require(
            rec["contraction"] < Q(69, 100) and 18 < derivative.lo <= derivative.hi < 26,
            "uniform bounds",
        )
        bands.append(
            dict(
                contraction_upper=pair(Box(rec["contraction"]), 7)[1],
                rho_prime_over_m2=pair(derivative, 7),
            )
        )
    anchors = []
    rotations = {}
    for m in MASSES + EDGES:
        key = point_key(m)
        row, t = slope(key, cases[key])
        if m in MASSES:
            anchors.append(row)
        rotations[m] = t
        require(row["covered_by_hierarchy"] == (m <= Q(9, 64)), "hierarchy test failed")
    base = point_key(BASE)
    cube = verify(base, cases[base])["cube"]
    windows = []
    for digits in WIDTHS:
        delta = Q(1, 10**digits)
        windows.append(window(cube, rotations[BASE - delta], rotations[BASE + delta], delta))
    return dict(
        wide_inverse_upper=pair(Box(broad["contraction"]), 7)[1],
        bands=bands,
        fixed=anchors,
        windows=windows,
    )


REPEAT = ("point", 1, 8, 140, 128)


def certify(raw, repeat=None):
    from count import prefix

    data = audit(raw)
    cases = dict(zip(keys(), raw, strict=True))
    a, b = Q(1, 16), Q(1, 8)

    def edge(m):
        key = point_key(m)
        return slope(key, cases[key])[1]

    lo, hi = edge(a), edge(b)
    if repeat is None:
        repeat = (HERE / "repeat.txt").read_text()
    require(slope(REPEAT, repeat)[1].overlaps(hi), "fixed-mass mesh mismatch")
    totals = {}
    for n in (10_000, 1_000_000, 10_000_000):
        for rho in (lo, hi):
            require(minimum(*neighbors(rho)) > n, "endpoint undecided")
        left, right = prefix(n, lo.lo), prefix(n, hi.hi)
        totals[str(n)] = right - left
    data["relative_count_mass_1_16_to_1_8"] = totals
    require(edge(Q(1, 10)).hi ** 2 < Q(1, 5000) < hi.lo**2, "irrational example")
    data["critical_mass_at_ratio_1_48"] = threshold()
    return data


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--integrate", action="store_true", help="recompute the ODE inputs")
    ap.add_argument("--mass", type=Q, help="solve at a specified fixed mass")
    args = ap.parse_args()
    require(not (args.mass is not None and args.integrate), "select one operation")
    if args.mass is not None:
        raw = json.loads((HERE / "receipts.json").read_bytes())
        require(
            certify(raw) == json.loads((HERE / "results.json").read_bytes()),
            "stored branch check",
        )
        k = point_key(args.mass)
        s = run(k)
        print(json.dumps(dict(result=slope(k, s)[0], raw=s), indent=2))
        return
    raw = json.loads((HERE / "receipts.json").read_bytes())
    expected = json.loads((HERE / "results.json").read_bytes())
    data = certify(raw)
    require(data == expected, "archived bounds differ")
    if args.integrate:
        fresh = certify([run(k) for k in keys()], run(REPEAT))
        require(fresh == data, "reintegration changed the reported bounds")
        print("Fresh flow enclosures.")
    else:
        print("Stored flow and derivative enclosures assumed.")
    print("Wide inverse and", len(data["bands"]), "mass intervals verified.")
    for x in data["fixed"]:
        print(x["mass"], x["rho"][0], x["excluded_physical_time_through"])
    for w in data["windows"]:
        print(w["halfwidth"], w["windings"], w["shortest_period"])
    print(data["relative_count_mass_1_16_to_1_8"])


if __name__ == "__main__":
    main()
