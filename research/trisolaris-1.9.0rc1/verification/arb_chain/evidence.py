"""Link a local inclusion to a submitted shooting calculation and two labelled brakes."""

from fractions import Fraction

from chain import ensure, initial, invariant, read, span, unspan
from flint import arb as A
from flint import ctx


def exact(s):
    """Parse a dyadic endpoint without a binary64 conversion."""
    m, e = map(int, s.split(":"))
    ensure(abs(e) <= 8192 and abs(m).bit_length() <= 1024, "dyadic scale")
    return Fraction(m) * Fraction(2) ** e


def rounding(interval, places=60):
    lo, hi = map(exact, interval)
    ensure(0 <= lo <= hi, "nonnegative ordered interval expected")
    precision = -1
    for i in range(places + 1):
        scale = 10**i
        a = (2 * scale * lo.numerator + lo.denominator) // (2 * lo.denominator)
        b = (2 * scale * hi.numerator + hi.denominator) // (2 * hi.denominator)
        if a != b:
            break
        value = a
        precision = i
    ensure(precision >= 0, "rounding is unresolved")
    if not precision:
        return str(value)
    v = str(value).zfill(precision + 1)
    return v[:-precision] + "." + v[-precision:]


def scale(a, t):
    return (a[0] * t, a[1] * t)


def plus(a, b):
    return (a[0] + b[0], a[1] + b[1])


def minus(a, b):
    return (a[0] - b[0], a[1] - b[1])


def norm2(a):
    return a[0] * a[0] + a[1] * a[1]


def mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def edge(q):
    return minus(q[1], q[0])


def positions(L):
    x, y, u, v = map(unspan, L["brake"])
    return [
        ((2 * x - u) / 3, (2 * y - v) / 3),
        ((2 * u - x) / 3, (2 * v - y) / 3),
        (-(x + u) / 3, -(v + y) / 3),
    ]


def triangle(q, t):
    sides = [norm2(minus(q[i], q[i - 1])) for i in range(3)]
    sides.sort(key=lambda a: float(a.mid()))
    a, b, c = sides
    ensure(a > 0 and a < b < c, "unresolved triangle ordering")
    x = (b - a) / (2 * c)
    y2 = b / c - (x + A(1) / 2) ** 2
    ensure(y2 > 0 and x > 0 and x < A(1) / 2, "unresolved shape")
    base = c.sqrt()
    return {
        "x": span(x),
        "y": span(y2.sqrt()),
        "T_free": span(t / (base * base.sqrt())),
        "sides": [span((v / c).sqrt()) for v in (a, b)],
    }


def brakes(p):
    legs = p["legs"]
    rot = (A(1), A(0))
    for j in range(1, len(legs) - 1, 2):
        a = edge(positions(legs[j]))
        b = edge(positions(legs[j + 1]))
        n = norm2(b)
        ensure(n > 0, "edge denominator")
        rot = mul(rot, scale(mul(a, (b[0], -b[1])), 1 / n))
        ensure(norm2(rot).contains(1), "inconsistent relative frame")
    right = positions(legs[-1])
    if len(legs) % 4 == 2:
        right = [scale(right[i], -1) for i in (1, 0, 2)]
    return [positions(legs[0]), [mul(rot, z) for z in right]]


def check_stability(p):
    if "stability" not in p:
        return "not_evaluated"
    q = p["stability"]
    intervals = [list(map(exact, q[k])) for k in ("trace", "trace_square")]
    ensure(all(x <= y for x, y in intervals), "trace bound order")
    unstable = any(x > 8 or y < -8 for x, y in intervals)
    ensure(q["result"] == ("linearly_unstable" if unstable else "inconclusive"), "trace status")
    return q["result"]


def inspect(p, r):
    """Internal checks on a stored witness. They do not establish any flow bounds."""
    ensure(
        p["format"] == "trisolaris.arb-chain.v1" and p["status"] == "local_inclusion", "format"
    )
    ensure(ctx.prec == p["precision"], "set the stated precision")
    original, energy = initial(r)
    ensure(energy == read(p["energy"]), "different energy")
    ensure(len(p["legs"]) == 2 * r["m"] and len(p["center"]) == r["m"], "arc count")
    post = read(p["post_radius"])
    radius = A((1, -p["radius_exponent"]))
    delta = read(p["delta_upper"])
    eps = read(p["defect_upper"])
    ensure(0 <= delta < 1 and 0 <= post < radius and eps >= 0, "invalid inclusion")
    if p.get("norm", "uniform") == "uniform":
        ensure(
            eps + delta * radius < radius and (eps / (1 - delta)).upper() <= post, "norm bound"
        )
    else:
        ensure(p["norm"] == "weighted", "norm type")
        weights = p["weights"]
        ensure(len(weights) == 6 * len(original), "wrong weight count")
        for row in weights:
            w, d, a = map(read, row)
            ensure(
                w > 0
                and w <= post
                and 0 <= d <= eps
                and a >= 0
                and a + d < w
                and (a / w).upper() <= delta,
                "invalid weighted test",
            )
    nodes = [[read(y) for y in row] for row in p["center"]]
    for q, z in zip(nodes, original, strict=True):
        ensure(
            all(abs(a - b) + post < A("1e-6") for a, b in zip(q, z, strict=True)),
            "different shooting node",
        )
        a, b, _, _, left, right = q
        ensure(
            a * 2 + b < -3 * radius and a + 2 * b > 3 * radius and min(left, right) > radius,
            "invalid chart",
        )
    t, u = invariant(nodes, energy, post)
    ensure(t > 0 and span(t) == p["T"] and span(u) == p["T_star"], "period mismatch")
    ensure(
        abs(A(str(r["T"])) / t - 1) < A("1e-7") and abs(A(str(r["Ts"])) / u - 1) < A("1e-7"),
        "different submitted period",
    )
    stops = brakes(p)
    deviations = []
    for q, k in zip(stops, ("q0", "q_stop"), strict=True):
        for pt, src in zip(q, r[k], strict=True):
            for a, y in zip(pt, src, strict=True):
                deviations.append((a - A(str(y))).abs_upper())
    ensure(all(x.is_finite() for x in deviations), "finite comparison")
    mismatch = max(deviations)
    ensure(mismatch < A("1e-6"), "brake positions do not match")
    clearance = min(exact(leg["distance"]) for leg in p["legs"])
    ensure(
        clearance > 0 and all(leg["steps"] > 0 for leg in p["legs"]), "invalid collision bound"
    )
    return dict(
        brakes=[triangle(q, t) for q in stops],
        T=p["T"],
        T_star=p["T_star"],
        stability=check_stability(p),
        steps=sum(leg["steps"] for leg in p["legs"]),
        minimum_distance_lower=str(clearance),
        brake_mismatch_upper=str(mismatch.upper().man_exp()),
    )


def gap(a, b):
    x, y = map(exact, a)
    u, v = map(exact, b)
    return max(x - v, u - y, 0)


def separate(a, b):
    period = gap(a["T_star"], b["T_star"])
    if period:
        return "period", period

    def mismatch(first, second):
        return max(gap(u, v) for u, v in zip(first["sides"], second["sides"], strict=True))

    both = min(
        max(mismatch(x, y) for x, y in zip(a["brakes"], z, strict=True))
        for z in (b["brakes"], b["brakes"][::-1])
    )
    ensure(both > 0, "unresolved pair")
    return "shape", both
