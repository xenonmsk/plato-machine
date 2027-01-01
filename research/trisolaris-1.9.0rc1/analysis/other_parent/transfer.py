"""Transfer the second-mode forecast to a parent with distinct brake shapes.

The parent receipt supplies the linear dynamics. Signed cubic data are external
inputs from the full-return calculation cited in README.md.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
LIB = HERE.parents[1] / "verification"
sys.path[:0] = [str(LIB / p) for p in ("return_proof", "normal_form", "return_events")]
import events  # noqa: E402
import proof  # noqa: E402
from flight import B, box, configure, decode, outward, potential, require, unique  # noqa: E402
from modes import RM, eigen, reduced  # noqa: E402

LAUNCH = HERE / "launch.json"
ROOT = HERE / "root.json"
PARAMS = HERE / "inputs.json"
PINS = {
    "inputs.json": "eef67ff4014145f22c33ae40da4e3da3a32d0aca472a890af25c919cf81b2b3b",
    "Dep2.v": "61f4d2b47474be112791f3e97b567c9f505dde45013f594da535fcc030b6b50b",
    "BrakeAtlas.tex": "add9766e8d5e0bc423997dcfb596563cc7eb7fead51646523302881044608f48",
}
MASS = (8, 12, 15)
GRID = 10**22
CREDIT = "Plato machine. Research direction by Konstantin Maltsev. Mathematics, software and internal checks by AI agents."


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes(), object_pairs_hook=unique)


def sources(data, dep, atlas):
    """Compare with the two upstream files as data. No source execution."""
    require(
        digest(dep) == PINS["Dep2.v"] and digest(atlas) == PINS["BrakeAtlas.tex"],
        "source digest",
    )
    sections = dep.read_text().split(":= [")
    coords, steps = (
        [int(x) for x in re.findall(r"-?\d+", line.split("].", 1)[0])] for line in sections[1:3]
    )
    require(coords == list(map(int, data["position_numerators"])) + [0] * 5, "source launch")
    require(
        len(steps) == 496 and min(steps) > 0 and sum(steps) == data["step_sum"], "source time"
    )
    tex = atlas.read_text()
    for (i, j), bounds in zip(("11", "12", "22"), data["twist"], strict=True):
        # The corollary writes the cross entry as T12 = T21.
        expr = (
            str(bounds[0])
            + "<T_{"
            + i
            + j
            + "}"
            + ("=T_{21}" if i != j else "")
            + "<"
            + str(bounds[1])
        )
        require(expr in tex, "source twist")
    require(r"\frac{378239953457975}{281474976710656}" in tex, "full source period")


def conversion(data):
    require(
        data["mass_order"] == list(MASS) and data["signed_actions"] == [-1, 1],
        "mass labels or actions",
    )
    a, b, c = (Q(int(t), 1 << data["position_bits"]) for t in data["position_numerators"])
    error = Q(1, 1 << data["source_error_bits"])
    full = Q(2 * data["step_sum"] * data["step_numerator"], 1 << data["step_bits"])
    require(full == Q(378239953457975, 281474976710656) and c < 0 and b < 0, "scale")
    # The source fixes q2-q1 to the negative x-axis. Divide by it, then reflect.
    with localcontext() as ctx:
        ctx.prec = 112

        def dec(t):
            return Decimal(t.numerator) / t.denominator

        launch = dict(
            x=str(dec(-a / c - Q(1, 2))),
            y=str(dec(b / c)),
            T=str(dec(full) / (-dec(c)) ** Decimal("1.5")),
            masses=list(map(str, MASS)),
            G=1,
        )
    r, t, ell = [box([val - error, val + error]) for val in (a, b, -c)]
    unit = dict(x=r / ell - B(1) / 2, y=-t / ell, half=box([full / 2] * 2) / (ell * ell.sqrt()))
    return launch, unit, ell


def inputs(data):
    launch, source, ell = conversion(data)
    # Check the decimal seed at a tolerance far below the uniqueness radius.
    stored = read(LAUNCH)
    require(
        all(abs(Q(stored[k]) - Q(launch[k])) < Q(1, 10**108) for k in ("x", "y", "T")),
        "decimal launch",
    )
    root = proof.inspect(LAUNCH, read(ROOT))
    result = root["arithmetic"]
    for name, point in source.items():
        lo, hi = map(Q, result["root_box"][name])
        require(
            B(lo.numerator) / lo.denominator < point < B(hi.numerator) / hi.denominator,
            "source box not strictly nested",
        )
    spec = result["spectrum"]
    require(
        spec["classification"] == "simple_elliptic"
        and spec["nonresonant_through"] == 4
        and root["least_labelled_period"] is True,
        "elliptic parent",
    )
    z = list(map(box, spec["reciprocal_indices"]))
    for v, (lo, hi) in zip(z, data["indices_1e4"], strict=True):
        require(lo < v * 10000 < hi, "mode order or trace")
    V, _, s = eigen(reduced(root), z)
    require(s[0] > 0 and s[1] < 0, "Krein orientations")
    M = RM(
        [[2 * V[i, 2 * j].real / (2 * abs(s[j])).sqrt() for j in range(2)] for i in range(2)]
    )
    require(not M.det().contains(0), "singular launch chart")
    x, y, t, m = decode(root)
    e = potential(x, y, m)
    # Unit edge rescales source lengths by 1/ell, actions by 1/sqrt(ell).
    u, v, w = [box(pair) * ell.sqrt() for pair in data["twist"]]
    require(u > 0 and u * w - v * v > 0, "indefinite twist")
    return dict(
        x=x,
        y=y,
        e=e,
        m=m,
        period=2 * t * e * e.sqrt(),
        frequency=(z[1] / 2).acos() / (2 * B.pi()),
        twist=w,
        basis=M,
        inverse=M.inv(),
        indices=z,
        source_edge=ell,
        root=root,
    )


def orbit_markers(root, expected):
    """Dilation maxima at successive visits to A and B, in physical time."""
    Interval = events.I
    require(
        tuple(map(Q, root["release"]["masses"])) == MASS and root["parameters"][-1] == 0,
        "wrong mass convention",
    )
    masses = [Interval(m) for m in MASS]
    steps, _, start, stop, duration, crossings, zeros = events.decode(root["event_log"])
    require(steps == root["counts"]["steps"], "step count")
    init = root["arithmetic"]["root_box"]
    X, Y, H = [Interval(*init[k]) for k in ("x", "y", "half")]
    for q, v in zip(start[:4], (-X - Q(1, 2), -Y, -X + Q(1, 2), -Y), strict=True):
        events.hull(q, v)
    events.hull(duration, H)
    start, stop = map(events.state_at_rest, (start, stop))
    _, raw = proof.mass.parse(root["output"])
    require(
        all(stop[i].overlaps(raw[key]) for i, key in enumerate(("rx", "ry", "sx", "sy"))),
        "terminal chart",
    )
    D, rate, e = events.mass_invariants(start, masses)
    require(
        D.contains(0) and rate.hi < 0 and e.lo > 0 and events.signed(events.area(start)) == 1,
        "initial brake",
    )
    D, rate, end_e = events.mass_invariants(stop, masses)
    require(D.contains(0) and rate.hi < 0 and e.overlaps(end_e), "last brake")
    events.scan(zeros, e, masses)
    letters = []
    for i, (t, derivative, z) in enumerate(crossings):
        require(
            events.signed(derivative) == (-1) ** (1 + i)
            and e.overlaps(events.mass_invariants(z, masses)[2]),
            "invalid crossing",
        )
        digit, _ = events.syzygy(z, derivative)
        letters.append((t, str(digit)))
    word = "".join(s for _, s in letters)
    require(events.signed(events.area(stop)) == (-1) ** len(letters), "crossing parity")
    peaks = [(Interval(0), start)] + [(t, z) for t, d, z in zeros if d.hi < 0] + [(H, stop)]
    require(len(peaks) == expected + 1, "missing or extra dilation maximum")
    char = []
    for i, (_, z) in enumerate(peaks):
        x, y, p, q = events.chart(z, 1, e, masses)
        centre = (
            (-Q(12134, 10000), Q(19526, 100000))
            if i % 2 == 0
            else (-Q(11716, 10000), Q(10455, 100000))
        )
        require(
            all((v - c).abs_upper() < Q(1, 50) for v, c in zip((x, y), centre, strict=True)),
            "outside disjoint shape windows",
        )
        char.append([events.outward(v) for v in (x, y, p, q)])
    if expected > 1:
        require(expected % 2 == 0, "paired trial requires even q")
        require(
            any(
                left[1] < right[0] or right[1] < left[0]
                for left, right in zip(char[0][:2], char[-1][:2], strict=True)
            ),
            "opposite brakes not separated",
        )
    block = []
    for j in range(expected):
        low, high = peaks[j][0].hi, peaks[j + 1][0].lo
        block.append("".join(s for t, s in letters if low < t.lo and t.hi < high))
    require("".join(block) == word, "ambiguous crossing order")
    return dict(half_blocks=block, word=word + word[::-1], peaks=char, scale=events.DIGITS)


def choose(c, cap, skip=()):
    """Least positive single-mode excitation among the declared primitive trials."""
    f = c["frequency"]
    options = []
    for q in range(2, cap + 1, 2):
        if q in skip:
            continue
        for j in range(1, q // 2 + 1):
            if math.gcd(q, j) > 1:
                continue
            gap = B(j) / q - f
            require(not gap.contains(0), "ambiguous detuning")
            if gap > 0:
                options.append((float(gap), q, j, gap))
    _, q, j, gap = min(options)
    require(all(gap < r[3] for r in options if r[1:3] != (q, j)), "ambiguous minimum")
    omega = 2 * B.pi() * gap
    action = omega / c["twist"]
    r = action.sqrt()
    shift = -c["e"].sqrt() * action * omega / 4
    require(shift < 0 and j % 2 == 1, "invalid excitation")
    seeds = []
    for factor in (100, 80, 120, 60):
        for sign in (1, -1):
            x, y = [
                c[name] + c["basis"][i, 1] * r * factor * sign / 100
                for i, name in enumerate(("x", "y"))
            ]
            e = potential(x, y, c["m"])
            period = q * (c["period"] + shift) / (e * e.sqrt())
            seeds.append(dict(x=str(float(x)), y=str(float(y)), T=str(float(period))))
    return dict(
        q=q,
        j=j,
        mode=2,
        scale=GRID,
        radius=outward(r, GRID),
        model=outward(shift, GRID),
        prediction=[outward(shift * 7 / 4, GRID)[0], outward(shift / 4, GRID)[1]],
        seeds=seeds,
    )


def prediction():
    configure()
    require(digest(PARAMS) == PINS["inputs.json"], "parent data changed")
    c = inputs(read(PARAMS))
    markers = orbit_markers(c["root"], 1)
    require(markers["half_blocks"] == ["13231231"], "parent itinerary")
    first = choose(c, 12)
    second = choose(c, 8, [first["q"]])
    return dict(
        format="trisolaris.external.axis.v1",
        credit=CREDIT,
        source=digest(PARAMS),
        root=digest(ROOT),
        mass_order=list(MASS),
        energy=-1,
        mark="full return from A to A",
        chi=1,
        scale=GRID,
        period=outward(c["period"], GRID),
        frequency=outward(c["frequency"], GRID),
        full_twist_22=outward(c["twist"], GRID),
        signed_actions=[-1, 1],
        inverse_chart=[[outward(c["inverse"][i, j], GRID) for j in range(2)] for i in range(2)],
        parent=markers,
        primary=first,
        secondary=second,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources", nargs=2, type=Path, metavar=("DEP2", "BRAKE_ATLAS"))
    p.add_argument("-o", "--output", type=Path)
    opts = p.parse_args()
    if opts.sources:
        sources(read(PARAMS), *opts.sources)
    result = prediction()
    if opts.output:
        with opts.output.open("x") as f:
            print(json.dumps(result, indent=2), file=f)
    print("Stored interval flight and external cubic bounds assumed.")
    for key in ("primary", "secondary"):
        t = result[key]
        print(key, t["q"], t["j"], "shift", [v / GRID for v in t["model"]])
