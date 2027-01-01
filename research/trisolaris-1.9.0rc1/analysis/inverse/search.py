"""Three-valued inverse selection on labelled, period-separated records."""

from __future__ import annotations

import argparse
import itertools
import re
from collections import Counter
from fractions import Fraction as Q

from catalogue import BASE, COUNTS, MANIFEST, PAIRS, PINS, I, require

LABELS = (0, 1, 2)
SCHEMA = "trisolaris.inverse.v1"


def number(value):
    require(isinstance(value, str) and 1 <= len(value) <= 180, "expected a decimal or rational")
    # Bound exponents before constructing a potentially huge exact number.
    require(
        re.fullmatch(
            r"[+-]?(?:(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d{1,3})?|\d+/\d+)", value, re.ASCII
        ),
        f"invalid number {value!r}",
    )
    return Q(value)


def interval(tokens):
    require(isinstance(tokens, list) and len(tokens) == 2, "two endpoints required")
    return I(*map(number, tokens))


def point_or_interval(value):
    parts = value.split(":")
    return I(number(value)) if len(parts) == 1 else interval(parts)


def query_parser():
    parser = argparse.ArgumentParser(
        prog="python analysis/inverse search", description=__doc__, allow_abbrev=False
    )
    parser.add_argument(
        "--family", choices=sorted(COUNTS), help="restrict the source inventory"
    )
    parser.add_argument("--id", help="restrict to a single catalogue identifier")
    scale = parser.add_mutually_exclusive_group()
    scale.add_argument("--energy", help="negative total energy, default −1")
    scale.add_argument(
        "--fit-period", help="solve for the physical scale giving this exact period"
    )
    scale.add_argument(
        "--fit-momentum", help="solve for the scale giving this signed nonzero J"
    )
    parser.add_argument(
        "--energy-window", help="negative energy filter, e.g. --energy-window=-2:-1"
    )
    parser.add_argument(
        "--masses", nargs=3, metavar=("M1", "M2", "M3"), help="each exact, low:high, or any"
    )
    parser.add_argument(
        "--order", choices=["fixed", "any"], default="fixed", help="allow permutations with any"
    )
    parser.add_argument(
        "--direction",
        choices=["recorded", "either"],
        default="recorded",
        help="allow time reversal with either",
    )
    parser.add_argument(
        "--period",
        nargs=2,
        metavar=("LOW", "HIGH"),
        help="least labelled period at requested energy",
    )
    parser.add_argument(
        "--momentum",
        "--J",
        metavar="J",
        help="positive, negative, zero, exact number, or low:high",
    )
    parser.add_argument(
        "--winding",
        type=int,
        nargs=3,
        metavar=("N12", "N13", "N23"),
        help="inertial pair windings",
    )
    parser.add_argument("--word", help="syzygy word in labels 123, optionally BLOCK*COUNT")
    parser.add_argument(
        "--cyclic", action="store_true", help="also accept cyclic shifts of the requested word"
    )
    parser.add_argument(
        "--syzygies", type=int, help="total number over the least labelled period"
    )
    parser.add_argument(
        "--thickness", nargs=2, metavar=("LOW", "HIGH"), help="virial thickness k"
    )
    parser.add_argument(
        "--stability",
        choices=["planar-elliptic", "planar-unstable", "spatial-elliptic", "spatial-unstable"],
        help="reduced linear classification",
    )
    parser.add_argument(
        "--normal-frequency",
        nargs=2,
        metavar=("LOW", "HIGH"),
        help="folded vertical frequency in cycles per period",
    )
    parser.add_argument(
        "--save", metavar="FILE", help="create an auditable JSON report and inertial launches"
    )
    parser.add_argument(
        "--json", action="store_true", help="print the same report to standard output"
    )
    return parser


def parse(tokens):
    request = vars(query_parser().parse_args(tokens))
    out = request.pop("save")
    as_json = request.pop("json")
    return request, out, as_json


class Query:
    def __init__(self, query):
        defaults = parse([])[0]
        require(isinstance(query, dict) and query.keys() == defaults.keys(), "query schema")
        self.raw = query
        for key, options in {
            "family": [None, *COUNTS],
            "direction": ["either", "recorded"],
            "order": ["fixed", "any"],
            "stability": [
                None,
                "planar-elliptic",
                "planar-unstable",
                "spatial-elliptic",
                "spatial-unstable",
            ],
        }.items():
            require(query[key] in options, f"unknown {key}")
        present = [
            key for key in ("energy", "fit_period", "fit_momentum") if query[key] is not None
        ]
        require(len(present) <= 1, "choose one scale")
        self.mode = present[0] if present else "energy"
        self.target = number(query[self.mode] if present else "-1")
        require(self.target != 0, "zero does not determine a scale")
        if self.mode == "energy":
            require(self.target < 0, "negative total energy required")
            require(I(-self.target).sqrt().lo > 0, "energy below square-root resolution")
        if self.mode == "fit_period":
            require(self.target > 0, "positive target period required")
        self.mass = [None] * 3
        if query["masses"] is not None:
            values = query["masses"]
            require(
                isinstance(values, list)
                and len(values) == 3
                and all(isinstance(v, str) for v in values),
                "three masses required",
            )
            self.mass = [None if v == "any" else point_or_interval(v) for v in values]
            require(all(m is None or m.lo > 0 for m in self.mass), "positive masses required")
        self.limits = {}
        if query["energy_window"] is not None:
            require(isinstance(query["energy_window"], str), "energy filter")
            ew = point_or_interval(query["energy_window"])
            require(ew.hi < 0, "energy window must be negative")
            self.limits["energy"] = ew
        for key in ("period", "thickness", "normal_frequency"):
            if query[key] is not None:
                box = interval(query[key])
                require(box.lo >= 0, "negative lower bound")
                self.limits[key] = box
        self.momentum = query["momentum"]
        if self.momentum is not None and self.momentum not in ("positive", "negative", "zero"):
            require(isinstance(self.momentum, str), "bad momentum")
            self.limits["momentum"] = point_or_interval(self.momentum)
        elif self.momentum == "zero":
            self.limits["momentum"] = I(0)
        self.order = (
            list(itertools.permutations(LABELS)) if query["order"] == "any" else [LABELS]
        )
        self.directions = (1, -1) if query["direction"] == "either" else (1,)
        self.syzygies = query["syzygies"]
        require(
            self.syzygies is None or type(self.syzygies) is int and self.syzygies >= 0,
            "syzygy count",
        )
        w = query["winding"]
        require(
            w is None or isinstance(w, list) and len(w) == 3 and all(type(x) is int for x in w),
            "integer winding tuple",
        )
        self.word = None
        require(type(query["cyclic"]) is bool, "cyclic flag")
        if query["word"] is not None:
            value = query["word"]
            require(isinstance(value, str) and len(value) <= 300000, "word size")
            match = re.fullmatch(r"([123]+)(?:\*([1-9][0-9]{0,5}))?", value)
            require(match is not None, "word format: 123 or 123*5")
            block = match[1]
            repeats = int(match[2] or 1)
            require(len(block) * repeats <= 300000, "word too long")
            self.word = block * repeats
        require(not query["cyclic"] or self.word is not None, "--cyclic requires --word")

    def scope(self, rows):
        result = [
            r
            for r in rows
            if (self.raw["family"] is None or self.raw["family"] == r.family)
            and (self.raw["id"] is None or self.raw["id"] == r.name)
        ]
        require(result, "empty source selection, check --id or --family")
        return result


def relabel(row, order, direction):
    masses = tuple(row.masses[j] for j in order)
    reverse = {str(label + 1): str(j + 1) for j, label in enumerate(order)}
    block = "".join(reverse[s] for s in row.block)
    pairs = {key: direction * n for key, n in zip(PAIRS, row.winding, strict=True)}
    winding = [pairs[tuple(sorted((order[i], order[j])))] for i, j in PAIRS]
    # At rest reversal retraces the same path. For a collinear start the first
    # syzygy stays at zero and its two neighbours have the same other label.
    return masses, winding, block


def decision(row, query, order, direction, values):
    if values is None:
        return ["momentum:incompatible_scale"], []
    no = []
    uncertain = []

    def test(key, x, target):
        if x is None:
            uncertain.append(key + ":unassessed")
        elif not x.overlaps(target):
            no.append(key)
        elif x.lo < target.lo or x.hi > target.hi:
            uncertain.append(key + ":boundary")

    masses, winding, block = relabel(row, order, direction)
    for j, (m, target) in enumerate(zip(masses, query.mass, strict=True)):
        if target is not None:
            test(f"mass_{j + 1}", m, target)
    for k, target in query.limits.items():
        test(k, values[k], target)
    if query.momentum in ("positive", "negative"):
        z = values["momentum"] * (1 if query.momentum == "positive" else -1)
        if z.hi <= 0:
            no.append("momentum")
        elif z.lo <= 0:
            uncertain.append("momentum:boundary")
    if query.raw["winding"] is not None and query.raw["winding"] != winding:
        no.append("winding")
    length = len(block) * row.repeats
    if query.syzygies is not None and query.syzygies != length:
        no.append("syzygies")
    if query.word is not None:
        if len(query.word) != length:
            no.append("word")
        else:
            full = block * row.repeats
            if query.raw["cyclic"]:
                if query.word not in full + full:
                    no.append("word")
            elif query.word != full:
                no.append("word")
    if query.raw["stability"] is not None:
        space, target = query.raw["stability"].split("-")
        known = row.plane if space == "planar" else ("elliptic" if row.normal else None)
        if known is None:
            uncertain.append(space + ":unassessed")
        elif target != known:
            no.append(space)
    return no, uncertain


def cube_root(x):
    """Relative dyadic outward rounding for a strictly positive interval."""

    def edge(q, up):
        require(q > 0, "cube root domain")
        scale = 1 << max(0, 224 + (q.denominator.bit_length() - q.numerator.bit_length()) // 3)
        target = q * scale**3
        low, high = 0, 1 << ((target.numerator.bit_length() + 2) // 3)
        while high - low > 1:
            mid = (high + low) // 2
            if mid**3 <= target:
                low = mid
            else:
                high = mid
        return Q(high if up and low**3 != target else low, scale)

    result = I(edge(x.lo, False), edge(x.hi, True))
    require(
        0 < result.lo and result.lo**3 <= x.lo <= x.hi <= result.hi**3, "cube root enclosure"
    )
    return result


def prop(row, query, direction):
    # q -> s² q, v -> v/s, P -> s³ P, J -> sJ, E -> E/s².
    spin = row.momentum * direction
    target = I(query.target)
    if query.mode == "energy":
        s = (-target).sqrt().inverse()
        length = (-target).inverse()
    elif query.mode == "fit_period":
        s = cube_root(target / row.period)
        length = s.square()
    else:
        if spin.lo == spin.hi == 0 or (spin * target).hi < 0:
            return None
        require(not spin.contains(0), "unresolved momentum sign in the input catalogue")
        s = target / spin
        length = s.square()
    energy = -length.inverse()
    period = row.period * length * s
    momentum = spin * s
    if query.mode == "fit_period":
        require(period.overlaps(target), "period scaling")
        period = target
    if query.mode == "fit_momentum":
        require(momentum.overlaps(target), "momentum scaling")
        momentum = target
    return dict(
        period=period,
        energy=energy,
        momentum=momentum,
        thickness=row.thickness,
        normal_frequency=row.normal,
        scale=s,
        length=length,
    )


def export(row, query, order, direction):
    masses, winding, block = relabel(row, order, direction)
    values = prop(row, query, direction)
    q = tuple(tuple(z * values["length"] for z in row.q[j]) for j in order)
    v = tuple(tuple(z * direction / values["scale"] for z in row.v[j]) for j in order)
    return dict(
        id=row.name,
        family=row.family,
        labels=[j + 1 for j in order],
        time_direction=direction,
        masses=[m.endpoints() for m in masses],
        positions=[[x.endpoints() for x in vec] for vec in q],
        velocities=[[x.endpoints() for x in vec] for vec in v],
        G=1,
        time=0,
        winding_12_13_23=winding,
        syzygy=dict(block=block, copies=row.repeats, count=len(block) * row.repeats),
        planar=row.plane,
        spatial="elliptic" if row.normal else None,
        **{k: (z.endpoints() if z is not None else None) for k, z in values.items()},
        sources=[
            dict(path=path, sha256=PINS[path], index=i) for path, i in row.sources.items()
        ],
        replay=list(row.replay),
    )


def search(rows, request):
    query = Query(request)
    scope = query.scope(rows)
    matches = []
    unresolved = []
    excluded = []
    for row in scope:
        rejected = []
        possible = []
        chosen = None
        for direction in query.directions:
            values = prop(row, query, direction)
            for order in query.order:
                no, uncertain = decision(row, query, order, direction, values)
                entry = {"labels": [i + 1 for i in order], "time_direction": direction}
                if no:
                    rejected.append(dict(**entry, failed=no))
                elif uncertain:
                    possible.append(dict(**entry, unknown=uncertain))
                else:
                    chosen = export(row, query, order, direction)
                    break
            if chosen:
                break
        if chosen:
            matches.append(chosen)
        elif possible:
            unresolved.append(dict(id=row.name, possibilities=possible, rejected=rejected))
        else:
            excluded.append(dict(id=row.name, rejected=rejected))
    return dict(
        schema=SCHEMA,
        base_commit=BASE,
        source_manifest_sha256=MANIFEST,
        scope="Finite catalogue only. Stored solution and spectral enclosures assumed.",
        launch_note="Bounds enclose one certified launch. Arbitrary points in the boxes need not return.",
        query=request,
        summary=dict(
            considered=len(scope),
            matched=len(matches),
            unresolved=len(unresolved),
            excluded=len(excluded),
            status="matched"
            if matches
            else ("unresolved" if unresolved else "excluded_in_catalogue"),
        ),
        matches=matches,
        unresolved=unresolved,
        excluded=excluded,
    )


def decimal(value):
    if value == 0:
        return "0"
    return f"{float(value):.12g}" if Q(1, 10**300) < abs(value) < 10**300 else str(value)


def summary(report):
    s = report["summary"]
    print(
        f"{s['status']}   |   {s['matched']} matched   {s['unresolved']} unresolved   "
        f"{s['excluded']} excluded   |   {s['considered']} catalogue entries"
    )
    if s["matched"]:
        print(
            f"{'ID':<26}  {'Energy ~':>16}  {'Period ~':>16}  {'J ~':>16}  {'Winding':>17}  {'Events':>7}  {'Planar / spatial'}"
        )
        for row in report["matches"]:

            def mid(k):
                return decimal(sum(map(Q, row[k])) / 2)

            winding = ",".join(map(str, row["winding_12_13_23"]))
            print(
                f"{row['id']:<26}  {mid('energy'):>16}  {mid('period'):>16}  {mid('momentum'):>16}  {winding:>17}  {row['syzygy']['count']:>7}  "
                f"{row['planar'] or '?'} / {row['spatial'] or '?'}"
            )
    if s["unresolved"]:
        missing = Counter(
            why for r in report["unresolved"] for why in r["possibilities"][0]["unknown"]
        )
        print("Unresolved first alternatives:", dict(missing))
    print(
        "Finite catalogue, stored enclosures. Use --json or --save for exact bounds and decisions."
    )
