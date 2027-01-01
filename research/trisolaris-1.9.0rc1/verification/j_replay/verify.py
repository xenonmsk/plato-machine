"""Validate an alternate fixed-point boundary problem for zero total momentum."""

import argparse
import json
import math
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "annulus_check"))
from check import B, Q, S, need  # noqa: E402

WIDE = (B(Q(299, 300), Q(301, 300)), B(Q(3, 4), Q(5, 4)), B(Q(3, 2), Q(79, 50)))
MAX = Q(13, 80)
BASE = Q(1, 8)


def inv(j):
    n = len(j)
    a = [[mid(x) for x in r] + [Q(i == k) for k in range(n)] for i, r in enumerate(j)]
    for i in range(n):
        k = max(range(i, n), key=lambda z: abs(a[z][i]))
        a[i], a[k] = a[k], a[i]
        pivot = a[i][i]
        need(pivot != 0, "singular matrix")
        a[i] = [x / pivot for x in a[i]]
        for k in range(n):
            if i == k:
                continue
            a[k] = [x - a[k][i] * y for x, y in zip(a[k], a[i], strict=True)]
    return [r[n:] for r in a]


def mid(x):
    return (x.l + x.r) / 2


def prod(C, x):
    return [sum(a * b for a, b in zip(row, x, strict=True)) for row in C]


def contraction(j):
    C = inv(j)
    E = [
        [
            int(i == k) - sum(c * r[k] for c, r in zip(row, j, strict=True))
            for k in range(len(j))
        ]
        for i, row in enumerate(C)
    ]
    return C, E


def decode(raw, profile):
    N, cuts, d = profile
    hdr, *lines, tail = raw.splitlines()
    need(
        hdr == f"return 1 202 {N} {cuts} {d}"
        and tail == "complete"
        and len(lines) == (24 if d == 4 else 8),
        "record format",
    )

    def f(x):
        need(len(x) <= 64 and abs(int(x, 16)) < 2**252, "fixed-point range")
        return Q(int(x, 16), S)

    def item(s):
        x, y = s.split()
        return B(f(x), f(y))

    values = list(map(item, lines))
    need(all(b.l > 0 for b in values[-4:]), "guard")
    return values[:4], [values[i : i + 4] for i in range(4, len(lines) - 4, 4)]


def request(profile, box):
    return " ".join(map(str, profile)) + "\n" + "\n".join(a.hex_bounds() for a in box) + "\n"


def integrate(profile, box):
    text = request(profile, box)
    proc = subprocess.run([HERE / "build/flight"], input=text, text=True, capture_output=True)
    need(not proc.returncode, proc.stderr)
    return proc.stdout


def ball(x, r):
    return B(x - r, x + r)


def bound(E, weight):
    return [
        sum(t.size() * w for t, w in zip(row, weight, strict=True)) / v
        for row, v in zip(E, weight, strict=True)
    ]


def apply(box, profile, raw=None):
    if raw is None:
        raw = integrate(profile, box)
    return raw, *decode(raw, profile)


def tangent_row(z, f, j, target):
    # Add the fourth equation: mass cubed times S equals tangent of target angle.
    m = z[3]
    y = f[:3] + [f[3] * m * m * m - target]
    if not j:
        return y, []
    return y, j[:3] + [
        [t * m * m * m + int(i == 3) * 3 * m * m * f[3] for i, t in enumerate(j[3])]
    ]


def midpoint_guess(m):
    return [Q(1), Q(1), mid(PI) / 2 / (1 + 8 * m**3)]


def improve(z, profile, cycles=1, adjust=False):
    # Generates point suggestions only. The checker needs no Newton correction.
    for _ in range(cycles):
        box = list(map(B, z))
        _, f, j = apply(box, profile)
        if adjust:
            f, j = tangent_row(box, f, j, adjust)
        n = 4 if adjust else 3
        H = inv([r[:n] for r in j[:n]])
        for i, r in enumerate(prod(H, f[:n])):
            z[i] = Q(round(S * (z[i] - mid(r))), S)
    return z


def powers(n):
    return Q(1, 2**n)


def decimal(x, d=16, up=False):
    k = (math.ceil if up else math.floor)(10**d * x)
    a, b = divmod(abs(k), 10**d)
    return ("-" if k < 0 else "") + str(a) + "." + str(b).zfill(d)


def show(x, d=16):
    return [decimal(x.l, d), decimal(x.r, d, True)]


def initial(m):
    z = midpoint_guess(m)
    return [Q(round(t * S), S) for t in z] + [m]


def check_record(
    m, radii, pf, record=None, adjust=False, wide=WIDE, speed=(Q(1, 4), Q(1), Q(2))
):
    if record is None:
        z = initial(mid(m))
        z = improve(z, (12, 24, 4), cycles=2 if pf[0] == 12 else 4, adjust=adjust)
        if pf[0] != 12:
            z = improve(z, pf, cycles=2, adjust=adjust)
        center = list(map(B, z))
        cube = [ball(v, r) for v, r in zip(z, radii, strict=True)]
        record = dict(
            center=list(map(str, z)),
            point=integrate((pf[0], pf[1], 1), center),
            cube=integrate(pf, cube),
        )
    z = list(map(Q, record["center"]))
    need(len(z) == 4 and all(t.denominator <= S * 1000000 for t in z), "centre")
    if not adjust:
        need(z[-1] == mid(m) and radii[-1] == m.r - mid(m), "mass mismatch")
    center = list(map(B, z))
    cube = [ball(v, r) for v, r in zip(z, radii, strict=True)]
    need(
        all(y.l < x.l <= x.r < y.r for x, y in zip(cube[:3], wide, strict=True)),
        "outside broad box",
    )
    _, f, _ = apply(center, (pf[0], pf[1], 1), record["point"])
    _, g, j = apply(cube, pf, record["cube"])
    n = 4 if adjust else 3
    if adjust:
        f, _ = tangent_row(center, f, [], adjust)
        _, j = tangent_row(cube, g, j, adjust)
        need(m.l < cube[-1].l <= cube[-1].r < m.r, "adjusted mass")
    C, E = contraction([r[:n] for r in j[:n]])
    diag = bound(E, radii[:n])
    defect = prod(C, f[:n])
    Fm = prod(C, [r[-1] for r in j[:n]])
    total = max(
        e + (b.size() + (0 if adjust else a.size() * radii[-1])) / w
        for e, a, b, w in zip(diag, Fm, defect, radii[:n], strict=True)
    )
    need(total < 1, f"contraction {float(total)} {list(map(float, diag))}")
    res = dict(cube=cube, total=total, shape=g[-1])
    if radii[0] < Q(1, 10**20):
        # Posterior displacement from the midpoint, for a single mass or an isolated target.
        err = max(v.size() for v in defect) / (1 - max(diag))
        need(err < radii[0], "posterior")
        res["point"] = [ball(v, err if i < n else 0) for i, v in enumerate(z)]
        slope = sum(j[-1][i].size() for i in range(3)) * err if not adjust else 0
        if not adjust:
            res["shape"] = f[-1] + ball(0, slope)
    if adjust:
        return record, res
    Slope = speed
    b = [ball(Q(0), r) for r in Slope]
    for k in range(4):
        b = [r - e for r, e in zip(prod(E, b), Fm, strict=True)]
        if k == 0:
            need(all(x.size() < y for x, y in zip(b, Slope, strict=True)), "derivative bound")
    rate = j[-1][-1] + sum(x * y for x, y in zip(j[-1][:3], b, strict=True))
    r = g[-1]
    res["slope"] = 2 * (3 * r + m * rate) / (PI * (1 + r * r * m * m * m * m * m * m))
    need(r.l > 0 and res["slope"].l > 0, "nonincreasing")
    return record, res


def broad(text=None, wide=WIDE, domain=B(0, MAX)):
    raw, _, J = apply([*wide, domain], (12, 36, 4), text)
    C, E = contraction([r[:3] for r in J[:3]])
    ratio = max(bound(E, [1, Q(13, 2), Q(9, 4)]))
    need(ratio < 1, "wide box nonuniqueness")
    return raw, ratio


def atan_series(t, n):
    # For 0 <= t <= 1/2 use the alternating series, rounding to a
    # common grid to keep subsequent rational expressions small.
    need(0 <= t.l <= t.r <= Q(1, 2), "arctangent range")
    unit = 1 << 230
    u = (t * t).floor_grid(unit)
    z = B(0)
    for k in range(n - 1, -1, -1):
        z = (Q(1, 2 * k + 1) - z * u).floor_grid(unit)
    radius = t.r ** (2 * n + 1) / (2 * n + 1)
    return (t * z + ball(0, radius)).floor_grid(unit)


PI = 4 * (atan_series(B(Q(1, 2)), 115) + atan_series(B(Q(1, 3)), 86))


def target(j, d):
    # tan(pi*j/(2*d)), with no circular dependence on the old solutions.
    x = PI * j / (2 * d)
    need(0 < x.l <= x.r < Q(1, 5), "target range")

    def series(j):
        terms = sum(
            Q((-1) ** k, math.factorial(2 * k + j)) * x.l ** (2 * k + j) for k in range(23)
        )
        error = Q(1, 5**46 * math.factorial(46)) + x.r - x.l
        return ball(terms, error).floor_grid(1 << 230)

    return series(1) / series(0)


GROUPS = [(65, 79, 147, 154), (79, 89, 144, 150), (89, 96, 142, 147), (96, 100, 140, 144)]


def wide_box(c, d):
    return (WIDE[0], B(Q(19, 20), Q(21, 20)), B(Q(c, 100), Q(d, 100)))


def cases():
    yield "primary", WIDE, B(0, MAX), 20
    for i, (a, b, c, d) in enumerate(GROUPS):
        yield f"extra{i}", wide_box(c, d), B(Q(a, 400), Q(b, 400)), b - a


def slab_rows():
    for name, box, dom, n in cases():
        for j in range(n):
            delta = (dom.r - dom.l) / (2 * n)
            m = ball(dom.l + (2 * j + 1) * delta, delta)
            first = name == "primary"
            radii = [Q(1, 2000), Q(1, 50 if first else 100), Q(1, 200 if first else 250), delta]
            yield (
                f"{name}-{j}",
                dict(
                    m=m,
                    radii=radii,
                    pf=(12, 32, 4),
                    wide=box,
                    speed=(Q(1, 4), Q(1), Q(2 if first else 4)),
                ),
            )


def points():
    for name, m, goal in [
        ("fixed", B(BASE), False),
        ("small", B(Q(1, 16)), False),
        ("lower", B(Q(1, 10)), False),
        ("near", ball(BASE, Q(1, 10**6)), target(34, 2343)),
        ("edge", B(Q(1, 4)), False),
        ("first", B(Q(24, 100), Q(1, 4)), target(1, 10)),
    ]:
        first = name in {"fixed", "near", "small", "lower"}
        yield (
            name,
            dict(
                m=m,
                radii=[powers(147)] * 3 + [powers(147) if goal else 0],
                pf=(23, 208, 4),
                wide=WIDE if first else wide_box(140, 144),
                adjust=goal,
                speed=(Q(1, 4), Q(1), Q(2 if first else 4)),
            ),
        )


def energy(cube):
    v, q, h, m = cube
    e = 8 * q * m * m / (2 + m)
    u = 2 * m * q * v
    E = 1 + m * e / (1 + e / 2) + m * e / (1 - e / 2) - v * v / 2 - 2 * m * u * u / (2 + m)
    need(E.l > 0, "nonpositive binding")
    return E, 4 * h * E * (E / 2).sqrt()


def phase(z):
    m = z["cube"][3]
    return (2 * atan_series(m * m * m * z["shape"], 40) / PI).floor_grid(S)


def launch(z):
    cube = z["point"]
    v, q, h, m = cube
    E, period = energy(cube)
    a = m / (2 + m)
    e = q * m * m * 8 / (2 + m)
    u = 2 * m * q * v
    x = [-a / e - Q(1, 2), -a / e + Q(1, 2), (1 - a) / e]
    dy = [a * u - v / 2, a * u + v / 2, -(1 - a) * u]
    for s in (x, dy, [t * y for t, y in zip(x, dy, strict=True)]):
        r = s[0] + s[1] + m * s[2]
        need(r.l <= 0 <= r.r, "inertial invariant")
    return dict(
        mass=show(m, 42),
        x=[show(t * E, 42) for t in x],
        vy=[show(t * (B(2) / E).sqrt(), 42) for t in dy],
        normalized_unit=show(period, 42),
    )


def gap(span):
    # Common continued-fraction prefix, stopping at the first split.
    need(0 < span.l <= span.r < 1, "expected a proper fraction")
    x, y = span.l, span.r
    a, b, c, d = 1, 0, 0, 1
    while x.denominator != 1 and x // 1 == y // 1:
        k = x // 1
        a, b, c, d = a * k + b, a, c * k + d, c
        x, y = 1 / (y - k), 1 / (x - k)
    k = math.ceil(x)
    f, g = sorted((Q(a, c), Q(a * (k - 1) + b, c * (k - 1) + d)))
    # The first split gives a containing Farey bracket. The mediant is a witness.
    need(
        f < span.l <= span.r < g
        and g.numerator * f.denominator - f.numerator * g.denominator == 1,
        "Farey gap",
    )
    med = Q(g.numerator + f.numerator, f.denominator + g.denominator)
    need(span.l <= med <= span.r, "missed shortest fraction")
    return f, g, med


def window_profile():
    return dict(
        m=ball(BASE, Q(1, 10**6)), radii=[Q(k, 10**6) for k in (2, 10, 6, 1)], pf=(12, 32, 4)
    )


def narrow(cube, radii):
    return [u + ball(0, r) for u, r in zip(cube, radii, strict=True)]


FACTORS = (6, 12, 18, 24, 30, 36, 42, 48)


def shortest(z, slope, power):
    t = Q(1, 10**power)
    area = narrow(z["point"], [t / 4, t, 2 * t, t])
    _, per = energy(area)
    r = phase(z)
    m = area[-1]
    dr = t * slope * m * m
    left, right, ratio = gap(r + ball(0, dr.r))
    need(r.r - dr.l < ratio < r.l + dr.l, "possible shortest fraction not proven interior")
    k, d = ratio.numerator, ratio.denominator
    need(d * per.r < (d + 1) * per.l, "physical order")
    return dict(
        power=power,
        neighbors=[str(left), str(right)],
        winding=[d - k, -k, -k],
        rotation=str(ratio),
        period=show(per * d, 30),
        next_lower=decimal(per.l * (d + 1), 30),
    )


def cutoff(z):
    p = phase(z)
    _, unit = energy(z["point"])
    left, r, b = gap(p)
    x, y, t = gap(p / (1 - p))
    return dict(
        rotation=show(p, 54),
        rotation_gap=[str(left), str(r)],
        absolute_gap=[str(x), str(y)],
        excluded_inner_through=t.denominator - 1,
        excluded_relative_through=b.denominator - 1,
        excluded_T_through=math.ceil(b.denominator * unit.l) - 1,
        **launch(z),
    )


def continue_rows(records):
    # Every mass is covered. At a seam verify both narrow boxes at the
    # common mass fit the new uniqueness box.
    seen = Q(0)
    previous = None
    apertures = []
    for label, wide, domain, n in cases():
        raw = records[label]
        _, k = broad(raw, wide, domain)
        need(k < Q(7, 10) and domain.l == seen, "mass cover gap")
        if previous is not None:
            need(
                all(a.l < b.l <= b.r < a.r for a, b in zip(wide, previous[:3], strict=True)),
                "seam",
            )
        zs = []
        for key, spec in slab_rows():
            if key.startswith(label + "-"):
                _, z = check_record(**spec, record=records[key])
                zs.append(z)
                need(z["cube"][3].l == seen, "mass band missing")
                seen = z["cube"][3].r
        need(len(zs) == n and seen == domain.r, "upper mass")
        previous = zs[-1]["cube"]
        pmin = min(energy(z["cube"])[1].l for z in zs)
        low = min(z["slope"].l for z in zs)
        high = max(z["slope"].r for z in zs)
        need(low > (18 if label == "primary" else 14) and high < 26, "rate bound")
        need(pmin > Q(39, 25), "unit time")
        apertures.append(
            dict(
                mass=[str(domain.l), str(domain.r)],
                bands=n,
                unit_lower=decimal(pmin, 9),
                injectivity_upper=decimal(k, 9, True),
                inclusion_upper=decimal(max(z["total"] for z in zs), 9, True),
                scaled_rate=show(B(low, high), 9),
            )
        )
    need(seen == Q(1, 4), "final mass")
    return apertures


def solve(records):
    names = (
        {a for a, *_ in cases()}
        | {a for a, _ in slab_rows()}
        | {a for a, _ in points()}
        | {"window"}
    )
    need(set(records) == names, "record set")
    segments = continue_rows(records)
    refined = {name: check_record(**spec, record=records[name])[1] for name, spec in points()}
    rate = check_record(**window_profile(), record=records["window"])[1]["slope"]
    need(Q(21572, 1000) < rate.l <= rate.r < Q(21575, 1000), "local derivative")
    windows = [shortest(refined["fixed"], rate, n) for n in FACTORS]
    data = {k: cutoff(refined[k]) for k in ("small", "lower", "fixed", "edge")}
    need(data["fixed"]["excluded_T_through"] > 10**25, "fixed-mass time")
    edge = phase(refined["edge"])
    need(Q(1, 10) < edge.l <= edge.r < Q(1, 9), "end rotation")
    for k, j, d in (("near", 34, 2343), ("first", 1, 10)):
        row = refined[k]
        r = phase(row)
        need(r.l < Q(j, d) < r.r, "target enclosure")
        period = energy(row["point"])[1] * d
        if k == "first":
            need(period.r < 11 * Q(39, 25), "global minimum")
        else:
            need(str(Q(j, d)) == windows[0]["rotation"], "does not match shortest")
        data[k] = dict(
            rotation=str(Q(j, d)),
            winding=[d - j, -j, -j],
            period=show(period, 39),
            **launch(row),
        )
    return dict(segments=segments, local_rate=show(rate, 9), solutions=data, windows=windows)


def load(name):
    return json.loads((HERE / name).read_bytes())


def regenerate(data):
    profiles = {**dict(slab_rows()), **dict(points()), "window": window_profile()}
    fresh = {}
    for label, wide, domain, _ in cases():
        fresh[label] = broad(None, wide, domain)[0]
    for key, spec in profiles.items():
        row = data[key]
        coordinates = list(map(Q, row["center"]))
        center = list(map(B, coordinates))
        cube = [ball(x, r) for x, r in zip(coordinates, spec["radii"], strict=True)]
        N, n, _ = spec["pf"]
        fresh[key] = dict(
            center=row["center"],
            point=integrate((N, n, 1), center),
            cube=integrate(spec["pf"], cube),
        )
    need(fresh == data, "native replay differs")
    return fresh


def compare(result):
    # These references are consumed only after all independent gates have passed.
    def overlap(x, y):
        need(max(Q(x[0]), Q(y[0])) <= min(Q(x[1]), Q(y[1])), "disjoint enclosures")

    a = result["solutions"]
    f = load("../fixed_j/results.json")
    prior = {s["mass"]: s for s in f["fixed"]}
    for key, m in (("fixed", "1/8"), ("small", "1/16"), ("lower", "1/10")):
        old, new = prior[m], a[key]
        overlap(old["rho"], new["rotation"])
        overlap(old["normalized_unit"], new["normalized_unit"])
        for name in ("x", "vy"):
            for x, y in zip(old[name], new[name], strict=True):
                overlap(x, y)
    for old, new in zip(f["windows"], result["windows"]):
        need(Q(old["halfwidth"]) == Q(1, 10 ** new["power"]), "wrong tolerance")
        need(old["windings"] == new["winding"], "wrong minimum")
        overlap(old["shortest_period"], new["period"])
    prior = load("../momentum/sample/nearest.json")["orbit"]
    overlap(prior["period"], a["near"]["period"])
    overlap(prior["mass"], a["near"]["mass"])
    for name in ("x", "vy"):
        for x, y in zip(prior[name], a["near"][name], strict=True):
            overlap(x, y)
    need(a["fixed"]["excluded_T_through"] > prior_bound(f), "time bound")


def prior_bound(report):
    return next(
        t["excluded_physical_time_through"] for t in report["fixed"] if t["mass"] == "1/8"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--integrate", action="store_true", help="repeat all native flights")
    parser.add_argument(
        "--compare", action="store_true", help="also inspect earlier reported endpoints"
    )
    args = parser.parse_args()
    raw = load("receipts.json")
    if args.integrate:
        raw = regenerate(raw)
    report = solve(raw)
    need(report == load("results.json"), "report differs")
    print(
        "Native trajectories recomputed."
        if args.integrate
        else "Stored trajectory enclosures assumed."
    )
    print("55 mass bands, 5 uniqueness boxes, 6 point studies and one derivative refinement.")
    print(
        "At m=1/8 physical periods excluded through",
        report["solutions"]["fixed"]["excluded_T_through"],
    )
    for k in ("near", "first"):
        z = report["solutions"][k]
        print(z["winding"], "mass", *z["mass"], "period", *z["period"])
    if args.compare:
        compare(report)
        print("Earlier results agree on the common inputs.")


if __name__ == "__main__":
    main()
