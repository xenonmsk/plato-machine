"""Check crossing data and reconstruct physical markers of the reflected map."""

from __future__ import annotations

import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "arb_mass"))
from prove import dyadic, parse, unique  # noqa: E402
from rational import Interval as I  # noqa: E402
from rational import require  # noqa: E402

CREDIT = (
    "Plato machine (by Konstantin Maltsev). AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2."
)
MASS = (Q(1), Q("0.7886"), Q("0.4065"))
PATCH = (Q("0.118347823"), Q("0.208817553"), Q(1, 64))
PARENT = HERE.parent / "normal_form/roots/S2.json"
BASE = HERE.parent / "arb_mass/examples"
DIGITS = 10**32


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def read(path):
    return json.loads(Path(path).read_bytes(), object_pairs_hook=unique)


def hull(a, b):
    require(a.lo <= b.lo <= b.hi <= a.hi, "not covered by event flight")


def outward(x):
    a, b = x.lo * DIGITS, x.hi * DIGITS
    return [a.numerator // a.denominator, -((-b.numerator) // b.denominator)]


def balls(parts, n):
    require(len(parts) == 4 * n, "wrong ball count")
    out = []
    for i in range(0, 4 * n, 4):
        a = dyadic(*parts[i : i + 2])
        b = dyadic(*parts[i + 2 : i + 4])
        require(b >= 0, "negative radius")
        out.append(I(a - b, a + b))
    return out


def decode(record):
    require(type(record) is str and record.endswith("\n"), "truncated event stream")
    lines = [line.split() for line in record.splitlines()]
    require(
        len(lines) >= 4 and len(lines[0]) == 5 and lines[0][:2] == ["event_monitor", "1"],
        "unresolved or missing event stream",
    )
    steps, cuts, count = map(int, lines[0][2:])
    require(
        1 < steps <= 100000 and 0 <= cuts <= 100000 and count == len(lines) - 4, "event count"
    )
    require(
        lines[1][0] == "event_initial"
        and lines[-2][0] == "event_final"
        and lines[-1][0] == "event_end",
        "bad event frame",
    )
    start = balls(lines[1][1:], 8)
    end = balls(lines[-2][1:], 8)
    duration = balls(lines[-1][1:], 1)[0]
    streams = {"event_area": [], "event_dilation": []}
    previous = 1
    for line in lines[2:-2]:
        name, k, *raw = line
        require(name in streams and previous <= int(k) < steps, "invalid step index")
        previous = int(k)
        t, slope, *z = balls(raw, 10)
        seq = streams[name]
        require(t.lo > (seq[-1][0].hi if seq else 0) and t.hi < duration.lo, "unordered zeros")
        require(not slope.contains(0), "unresolved slope")
        seq.append((t, slope, z))
    return steps, cuts, start, end, duration, streams["event_area"], streams["event_dilation"]


def signed(x):
    require(not x.contains(0), "unresolved sign")
    return 1 if x.lo > 0 else -1


def area(z):
    return z[0] * z[3] - z[1] * z[2]


def syzygy(z, slope):
    r, v, s, w, u, U, b, B = z
    require(area(z).contains(0), "not collinear")
    rate = u * w - v * b + r * B - U * s
    require(
        rate.overlaps(slope) and signed(rate) == signed(slope), "inconsistent area derivative"
    )
    dots = ((s - r) * r + (w - v) * v, (r - s) * s + (v - w) * w, -r * s - v * w)
    mid = [i + 1 for i, x in enumerate(dots) if x.lo > 0]
    require(len(mid) == 1, "uncertain physical label")
    return mid[0], dots[mid[0] - 1]


def mass_invariants(z, masses=MASS):
    """D, D' and negative energy with the mass metric, without rounding to floats."""
    a, b, c = masses
    M = a + b + c
    r, s, u, v, f, g, h, k = z
    D, twice_K, potential, L = I(0), I(0), I(0), I(0)
    for w, x, y, p, q in (
        (a * c, r, s, f, g),
        (b * c, u, v, h, k),
        (a * b, r - u, s - v, f - h, g - k),
    ):
        D += (x * p + y * q) * (w / M)
        twice_K += (p.square() + q.square()) * (w / M)
        potential += (x.square() + y.square()).sqrt().inverse() * w
        L += (x * q - y * p) * (w / M)
    require(L.contains(0), "angular momentum")
    return D, twice_K - potential, potential - twice_K / 2


def chart(z, orientation, energy, masses=MASS):
    # d goes from the first body to the second. Rotate d to the positive real
    # axis and conjugate at odd marks. Momenta are normalized to energy -1.
    a, b, c = masses
    r, s, u, v, f, g, h, k = z
    dx, dy = u - r, v - s
    den = (dx.square() + dy.square()) * 2
    x = -(dx * (r + u) + dy * (s + v)) / den
    y = (dy * (r + u) - dx * (s + v)) * orientation / den
    p = (f * a + h * b) * (c / (a + b + c))
    q = (g * a + k * b) * (c / (a + b + c))
    factor = energy.sqrt()
    return x, y, -(dx * p + dy * q) * factor, (dy * p - dx * q) * factor * orientation


def member(x, y):
    a, b, d = PATCH
    if x.hi < a - d or x.lo > a + d or y.hi < b - d or y.lo > b + d:
        return False
    require(
        a - d < x.lo <= x.hi < a + d and b - d < y.lo <= y.hi < b + d,
        "ambiguous section boundary",
    )
    return True


def scan(sequence, binding, masses):
    rows = []
    for j, (t, slope, z) in enumerate(sequence):
        D, rate, energy = mass_invariants(z, masses)
        require(energy.overlaps(binding), "energy at section")
        require(
            D.contains(0) and rate.overlaps(slope) and signed(rate) == signed(slope),
            "dilation test",
        )
        require(signed(slope) == (-1 if j % 2 else 1), "wrong dilation orientation")
        # Every simultaneous rest has D=0. Excluding zero velocity at
        # *all* interior D roots checks the period independently of the
        # shooting worker's own terminal-suffix argument.
        lower = max(v.abs_lower() for v in z[4:])
        q = lower * DIGITS
        vel = q.numerator // q.denominator
        require(vel > 0, "possible interior brake")
        rows.append(dict(time=outward(t), slope=outward(slope), mark=None, velocity_floor=vel))
    require(len(rows) % 2 == 1, "wrong dilation parity")
    return rows


def state_at_rest(z):
    require(all(x.contains(0) for x in z[4:]), "not a brake")
    return z[:4] + [I(0)] * 4


def same_parent(proof):
    """Identify the opposite brake using the original wide uniqueness cube."""
    original = read(PARENT)
    _, raw = parse(original["output"])
    z = [raw[k] for k in ("rx", "ry", "sx", "sy")] + [I(0)] * 4
    root = original["arithmetic"]["root_box"]
    h = I(*root["half"])
    dx, dy = z[2] - z[0], z[3] - z[1]
    length = (dx.square() + dy.square()).sqrt()
    x, y, *_ = chart(z, -1, I(1))
    wide = read(BASE / "proofs/S2.json")["arithmetic"]["root_box"]
    for name, v in zip(("x", "y", "half"), (x, y, h / (length * length.sqrt())), strict=True):
        lower, upper = map(Q, wide[name])
        core = I(*root[name])
        require(
            lower < v.lo <= v.hi < upper and lower < core.lo <= core.hi < upper,
            "parent reflection outside uniqueness box",
        )
        require(v.overlaps(core), "inconsistent parent coordinates")
        hull(I(*proof["arithmetic"]["root_box"][name]), core)


def fold_certificate(inner, outer, stop, n):
    """Require two previously verified root receipts and half-step endpoint containment."""
    require(n % 2 == 1, "a reflected half must have odd marked length")
    a, b = inner["arithmetic"], outer["arithmetic"]
    require(
        a["mass_box"] == b["mass_box"]
        and outer["least_labelled_period"] is True
        and outer["status"] == "local_interval_inclusion",
        "different domain or unverified return",
    )
    dx, dy = stop[2] - stop[0], stop[3] - stop[1]
    length = (dx.square() + dy.square()).sqrt()
    x, y, *_ = chart(stop, -1, I(1))
    h = I(*a["root_box"]["half"])
    # Rotating, reflecting and rescaling to a unit edge gives another zero
    # on the same mass domain. It must lie in the outer uniqueness box.
    for key, opposite in zip(
        ("x", "y", "half"), (x, y, h / (length * length.sqrt())), strict=True
    ):
        core, wide = I(*a["root_box"][key]), I(*b["root_box"][key])
        for t in (core, opposite):
            require(wide.lo < t.lo <= t.hi < wide.hi, "fold not inside uniqueness domain")
        require(opposite.overlaps(core), "incompatible endpoints")
    require(length.contains(1), "dilation not one")


def check(record, proof, *, parent=False, control_bits=None, fold=None):
    steps, cuts, start, stop, time, syzygies, zeros = decode(record)
    require(
        proof["least_labelled_period"] is True
        and proof["status"] == "local_interval_inclusion",
        "missing physical closure",
    )
    arithmetic = proof["arithmetic"]
    embedded = "event_log" in proof and control_bits is None
    if embedded:
        require(
            record == proof["event_log"] and steps == proof["counts"]["steps"],
            "wrong event binding",
        )
    mb = proof["parameters"][6] if embedded else (0 if control_bits is None else control_bits)
    require(type(mb) is int and (mb == 0 or 310 <= mb <= 500), "outside S2 parent domain")
    dm = Q(1, 1 << mb) if mb else Q(0)
    masses = [I(c - dm, c + dm) for c in MASS]
    for mass, interval, domain in zip(
        masses, arithmetic["mass_box"], read(PARENT)["arithmetic"]["mass_box"], strict=True
    ):
        hull(I(*domain), mass)
        hull(I(*interval), mass)
        if embedded:
            hull(mass, I(*interval))
    require(tuple(map(Q, proof["release"]["masses"])) == MASS, "wrong mass order")
    coords = arithmetic["root_box"]
    X, Y, H = [I(*coords[k]) for k in ("x", "y", "half")]
    hull(time, H)
    for bound, exact in zip(start[:4], (-X - Q(1, 2), -Y, -X + Q(1, 2), -Y), strict=True):
        hull(bound, exact)
    start = state_at_rest(start)
    stop = state_at_rest(stop)
    _, raw = parse(proof["output"])
    require(
        all(stop[i].overlaps(raw[k]) for i, k in enumerate(("rx", "ry", "sx", "sy"))),
        "terminal disagreement",
    )
    D, rate, binding = mass_invariants(start, masses)
    require(
        binding.lo > 0 and D.contains(0) and rate.hi < 0 and signed(area(start)) == 1, "launch"
    )
    D, rate, e = mass_invariants(stop, masses)
    require(e.overlaps(binding) and D.contains(0) and rate.hi < 0, "arrival")
    factor = binding * binding.sqrt()
    require((H * 2 * factor).overlaps(I(*arithmetic["T_star"])), "normalized period")
    letters = []
    for i, (t, slope, z) in enumerate(syzygies):
        require(signed(slope) == (-1 if i % 2 == 0 else 1), "area orientation")
        label, angle = syzygy(z, slope)
        require(mass_invariants(z, masses)[2].overlaps(binding), "energy at syzygy")
        require(outward(angle)[0] > 0, "label margin below storage precision")
        letters.append((t, slope, label, angle))

    require(signed(area(stop)) == (-1) ** len(letters), "terminal orientation")
    rows = scan(zeros, binding, masses)
    stages = [(I(0), start, None)]
    for i, (t, slope, z) in enumerate(zeros):
        if slope.hi < 0:
            x, y, *_ = chart(z, 1, binding, masses)
            if member(x, I(y.abs_lower(), y.abs_upper())):
                stages.append((t, z, i))
    stages.append((H, stop, None))
    marks = []
    for j, (t, z, index) in enumerate(stages):
        orient = (-1) ** j
        require(signed(area(z)) == orient, "incorrect marker reflection")
        physical = chart(z, orient, binding, masses)
        require(member(*physical[:2]), "outside return window")
        if index is not None:
            rows[index]["mark"] = j
        marks.append(
            dict(
                mark=j,
                orientation=orient,
                time=outward(t),
                normalized_time=outward(t * factor),
                chart=[outward(q) for q in physical],
            )
        )
    n = len(marks) - 1
    l0 = chart(start, 1, binding, masses)
    l1 = chart(stop, (-1) ** n, binding, masses)
    if parent:
        require(n == 1, "parent mismatch")
        same_parent(proof)
        require(fold is None, "ambiguous fold")
        primitive, chi = 1, 2
    elif fold is not None:
        require(embedded, "fold requires the complete primary receipt")
        fold_certificate(proof, fold, stop, n)
        primitive, chi = n, 2
    else:
        require(
            any(not a.overlaps(b) for a, b in zip(l0[:2], l1[:2], strict=True)),
            "half-return shape not separated",
        )
        primitive, chi = 2 * n, 1
    blocks = []
    for (t0, _, _), (t1, _, _) in zip(stages, stages[1:]):
        require(t0.hi < t1.lo, "mark clock")
        blocks.append(
            "".join(str(mid) for t, _, mid, _ in letters if t0.hi < t.lo and t.hi < t1.lo)
        )
    word = "".join(str(a[2]) for a in letters)
    require("".join(blocks) == word, "marker versus crossing unresolved")
    result = []
    for direction, stream in ((1, letters), (-1, reversed(letters))):
        for t, slope, label, angle in stream:
            epoch = t if direction == 1 else H * 2 - t
            result.append(
                dict(
                    time=outward(epoch),
                    normalized_time=outward(epoch * factor),
                    derivative=outward(slope * direction),
                    middle=label,
                    margin_lower=outward(angle)[0],
                )
            )
    for a, b in zip(result, result[1:]):
        require(
            a["time"][1] < b["time"][0] and a["normalized_time"][1] < b["normalized_time"][0],
            "crossing times too close to print",
        )
    require(
        all(s["derivative"][0] > 0 or s["derivative"][1] < 0 for s in result),
        "syzygy derivative prints zero",
    )
    require(
        all(s["slope"][0] > 0 or s["slope"][1] < 0 for s in rows),
        "dilation derivative prints zero",
    )
    return dict(
        format="trisolaris.reflected-events.v1",
        credit=CREDIT,
        source_sha256=sha(record.encode()),
        scale=DIGITS,
        steps=steps,
        subdivisions=cuts,
        mass_box=[m.endpoints() for m in masses],
        mass_bits=mb,
        patch=[str(a) for a in PATCH],
        half_blocks=blocks,
        word=word + word[::-1],
        least_marked_period=primitive,
        chi=chi,
        marks=marks,
        dilation_zeros=rows,
        physical_period=outward(H * 2),
        normalized_period=outward(I(*arithmetic["T_star"])),
        syzygies=result,
    )


PLAN = HERE.parents[1] / "analysis/returns/plan.json"
PLAN_SHA = "805391269b4aac50f7c2086d5adb44c71e1c605bafee46bfa27f4e0a8f81556f"


def winding(report):
    """Winding of linear parent modes under the nearest-parent phase convention.

    If a step is too near the branch cut the winding is left unresolved.
    This is a discrete observable. No lift of an unobserved path is inferred.
    """
    import math

    from flint import arb as B
    from flint import ctx

    require(sha(PLAN.read_bytes()) == PLAN_SHA, "changed forecast file")
    plan = read(PLAN)
    for relative, expected in plan["source"].items():
        require(
            sha((HERE.parents[1] / relative).read_bytes()) == expected, "changed parent input"
        )
    q = report["least_marked_period"]
    marks = report["marks"]
    require(
        type(q) is int
        and q >= 2
        and report["chi"] == 1 + q % 2
        and q * report["chi"] == 2 * (len(marks) - 1),
        "incompatible marked period",
    )
    require(
        report["scale"] == DIGITS and report["patch"] == list(map(str, PATCH)),
        "wrong event convention",
    )

    def scan_constant(pair, unit):
        a, b = pair
        require(type(a) is int and type(b) is int and a <= b, "bad integer interval")
        return (B(a) / unit).union(B(b) / unit)

    def exact(x):
        v = Q(x)
        return B(v.numerator) / v.denominator

    def base(pair):
        return exact(pair[0]).union(exact(pair[1]))

    resolution = 10**18

    def outer(x):
        require(x.is_finite(), "nonfinite argument")
        y = x * resolution
        return [int(y.lower().floor().unique_fmpz()), int(y.upper().ceil().unique_fmpz())]

    with ctx.workprec(224):
        x0, y0 = [base(read(PARENT)["arithmetic"]["root_box"][k]) for k in ("x", "y")]
        physical = report["mass_box"]
        for interval, given, center in zip(
            physical, read(PARENT)["arithmetic"]["mass_box"], MASS, strict=True
        ):
            hull(I(*given), I(*interval))
            require(I(*interval).contains(center), "different S2 masses")
        a, b, c = map(base, physical)
        E = (
            a * b
            + a * c / ((x0 + B(1) / 2) ** 2 + y0 * y0).sqrt()
            + b * c / ((x0 - B(1) / 2) ** 2 + y0 * y0).sqrt()
        )
        (a, b), (c, d) = [
            [scan_constant(v, plan["matrix_scale"]) for v in row]
            for row in plan["modal_matrix"]
        ]
        det = a * d - b * c
        require(not det.contains(0), "singular launch projection")
        factor = 1 / (2 * det * E.sqrt())
        paths = [[], []]
        for j, row in enumerate(marks):
            require(row["mark"] == j and row["orientation"] == (-1) ** j, "marker orientation")
            x, y, p, r = [scan_constant(pair, DIGITS) for pair in row["chart"]]
            x, y = x - x0, y - y0
            paths[0].append((a * x + b * y, (d * p - c * r) * factor))
            paths[1].append((c * x + d * y, (a * r - b * p) * factor))
        result = []
        numbers = []
        for k, path in enumerate(paths):
            f = scan_constant(plan["frequencies"][k], plan["frequency_scale"])
            require(f > 0 and f < 1, "ambiguous frequency")
            tau = B.pi() * 2
            sn, cs = (tau * f).sin_cos()
            require(path[0][1].is_zero() and path[-1][1].is_zero(), "nonreal endpoints")
            lifted = path + [(x, -y) for x, y in reversed(path[:-1])]
            gaps = []
            norms = []
            for (x, y), (u, v) in zip(lifted, lifted[1:]):
                norm = (x * x + y * y).sqrt()
                require(norm > 0, "zero or unresolved modal amplitude")
                norms.append(norm)
                real = x * u + y * v
                imag = x * v - y * u
                # Rotate by minus the parent frequency before choosing Arg.
                r, i = real * cs + imag * sn, imag * cs - real * sn
                require(r > 0 or not i.contains(0), "angular cut unresolved")
                offset = B.atan2(i, r) / tau
                require(abs(offset) < B(1) / 2, "angular branch unresolved")
                gaps.append(offset)
            require(
                all(a.overlaps(b) for a, b in zip(gaps, reversed(gaps), strict=True)),
                "reversal of the lifted phase",
            )
            if report["chi"] == 2:
                require(
                    all(p.overlaps(r) for p, r in zip(path[0], path[-1], strict=True)),
                    "open half cycle",
                )
                require(
                    all(u.overlaps(v) for u, v in zip(gaps[:q], gaps[q:], strict=True)),
                    "inconsistent folded phases",
                )
                gaps = gaps[:q]
                norms = norms[:q]
            total = sum(gaps, B(0)) + q * f
            turn = total.unique_fmpz()
            require(turn is not None, "winding estimate not isolated")
            numbers.append(int(turn))
            gap = min(outer(B(1) / 2 - abs(x))[0] for x in gaps)
            amp = min(outer(x)[0] for x in norms)
            require(amp > 0 and gap > 0, "storage grid too coarse")
            result.append(
                dict(
                    cut_gap_lower=gap,
                    amplitude_lower=amp,
                    deviation_from_parent=[outer(x) for x in gaps],
                    total=outer(total),
                )
            )
    return dict(
        winding=numbers,
        gcd=math.gcd(q, *numbers),
        modes=result,
        scale=resolution,
        plan_sha256=PLAN_SHA,
        convention="linear modes, nearest parent frequency in turns",
    )
