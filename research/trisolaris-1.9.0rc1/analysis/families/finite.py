"""Exact finite comparisons on verified Trisolaris records. No integration.

The checks assume the supplied shooting and parent enclosures are valid.
Use the catalogue and atlas replay tools to check those inputs separately.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import math
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GRID = 1 << 256
PLANE = 1 << 160
Interval = tuple[Q, Q]
Point = tuple[int, int, int, int]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def _object(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "Duplicate JSON key")
    return obj


def _bad(value):
    raise ValueError(f"Nonfinite number {value}")


def parse(raw):
    return json.loads(raw, object_pairs_hook=_object, parse_constant=_bad)


def dyadic(x):
    a, b = map(int, x.split(":"))
    require(abs(b) <= 8192 and a.bit_length() <= 2048, "Unsupported dyadic")
    return Q(a) * Q(2) ** b


def interval(a, b):
    require(a <= b, "Reversed interval")
    return Q(a), Q(b)


def sign(bounds):
    lo, hi = bounds
    return 1 if lo > 0 else -1 if hi < 0 else 0


def absolute(bounds):
    lo, hi = bounds
    if hi < 0:
        return -hi, -lo
    if lo < 0:
        return Q(0), max(hi, -lo)
    return lo, hi


def midpoint(bounds):
    return float(sum(bounds) / 2)


def displacement(node_pairs, error, power=2):
    """Second or fourth moment of the normalized offset of the middle body at Euler nodes."""
    require(len(node_pairs) > 0 and error >= 0, "Invalid posterior")
    require(power in (2, 4), "Unsupported moment")
    lower = upper = 0
    for a, b in node_pairs:
        # All four extreme sums and differences are enclosed. Never
        # divide by an edge that could reverse or vanish.
        require(2 * a + b + 3 * error < 0 and a + 2 * b - 3 * error > 0, "Node order")
        x = max(0, abs(a + b) - 2 * error)
        y = abs(a + b) + 2 * error
        lower += math.floor(GRID * (3 * x / (2 * (b - a + 2 * error))) ** power)
        upper += math.ceil(GRID * (3 * y / (2 * (b - a - 2 * error))) ** power)
    scale = len(node_pairs) * GRID
    return interval(Q(lower, scale), Q(upper, scale))


def rounded_box(x, y):
    """Half a last printed decimal unit in each coordinate, rounded out."""
    result = []
    for s in (x, y):
        require(isinstance(s, str) and "." in s and s.split(".")[-1].isdigit(), "Decimal")
        radius = Q(1, 2 * 10 ** len(s.split(".")[-1]))
        result.extend((math.floor((Q(s) - radius) * PLANE), math.ceil((Q(s) + radius) * PLANE)))
    return tuple(result)


def phase_box(box):
    a, b, c, d = [interval(*map(dyadic, j)) for j in box]

    def sq(z):
        lower, h = absolute(z)
        return lower * lower, h * h

    def diff(x, y):
        return x[0] - y[1], x[1] - y[0]

    def norm(x, y):
        return tuple(a + b for a, b in zip(sq(x), sq(y)))

    a, b, c = sorted((norm(a, b), norm(c, d), norm(diff(a, c), diff(b, d))))
    if not (0 < a[0] <= a[1] < b[0] <= b[1] < c[0]):
        raise ValueError("order")
    x = (b[0] - a[1]) / (2 * c[1]), (b[1] - a[0]) / (2 * c[0])
    y = b[0] / c[1] - (x[1] + Q(1, 2)) ** 2, b[1] / c[0] - (x[0] + Q(1, 2)) ** 2
    return (
        math.floor(x[0] * PLANE),
        math.ceil(x[1] * PLANE),
        math.isqrt(math.floor(y[0] * PLANE * PLANE)),
        1 + math.isqrt(math.floor(y[1] * PLANE * PLANE)),
    )


def bind_point(actual, display):
    require(
        all(display[j] <= actual[j] <= actual[j + 1] <= display[j + 1] for j in (0, 2)),
        "Unbound printed point",
    )
    return actual


def distance(a: Point, b: Point):
    return max(0, a[0] - b[1], b[0] - a[1], a[2] - b[3], b[2] - a[3])


def packing(points: dict[str, Point]):
    """A deterministic nested packing, without a claim of optimality."""
    require(points, "No release boxes")
    first = min(points)
    order = [(first, None)]
    nearest = {k: distance(p, points[first]) for k, p in sorted(points.items()) if k != first}
    while nearest:
        k = max(nearest, key=nearest.get)
        d = nearest.pop(k)
        if d == 0:
            break
        order.append((k, d))
        for j in nearest:
            nearest[j] = min(nearest[j], distance(points[k], points[j]))
    scales = []
    for bits in (2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 30, 40):
        edge = PLANE >> bits
        count = sum(d is None or d > edge for _, d in order)
        scales.append(dict(bits=bits, diameter=f"1/{1 << bits}", lower_bound=count))
    return {
        "phases": len(points),
        "scale": str(PLANE),
        "boxes": {k: list(map(str, v)) for k, v in sorted(points.items())},
        "greedy": [[k, str(n) if n is not None else None] for k, n in order],
        "scales": scales,
    }


@dataclass(frozen=True)
class Record:
    name: str
    parent: int
    m: int
    ell: int
    branch: int
    period: Interval
    base_period: Interval
    offset: Interval

    @property
    def shift(self):
        return interval(
            self.period[0] / (self.m * self.base_period[1]) - 1,
            self.period[1] / (self.m * self.base_period[0]) - 1,
        )

    @property
    def phase(self):
        return Q(self.ell, self.m)


def compare(a: Record, b: Record):
    """Order strict departures, sharing the same uncertain parent exactly."""
    require(a.parent == b.parent and a.base_period == b.base_period, "Different parents")
    # sign(|A-P| - |B-P|) = sign((A-B)(A+B-2P)) unless both vanish.
    x, y = (t / a.m for t in a.period)
    v, w = (t / b.m for t in b.period)
    lo, hi = a.base_period
    period_order = sign((x - w, y - v)) * sign((x + v - 2 * hi, y + w - 2 * lo))
    node_order = sign((a.offset[0] - b.offset[1], a.offset[1] - b.offset[0]))
    if not period_order or not node_order:
        return "unresolved"
    return "concordant" if period_order == node_order else "discordant"


class Sources:
    def __init__(self, root=ROOT):
        self.root = root
        self.hashes = {}

    def raw(self, path):
        data = (self.root / path).read_bytes()
        digest = hashlib.sha256(data).hexdigest()
        require(self.hashes.setdefault(path, digest) == digest, "Changed source")
        return data

    def obj(self, path):
        raw = self.raw(path)
        return parse(gzip.decompress(raw) if path.endswith(".gz") else raw)

    def table(self, path):
        return list(csv.DictReader(io.StringIO(self.raw(path).decode("utf-8"))))


def node_period(data, values, error, energy):
    """Check the reported positive normalized period against the duration box."""
    require(energy < 0 and error >= 0, "Invalid energy or radius")
    require(values and all(min(x, y) > error for x, y in values), "Nonpositive leg")
    t = 2 * sum(x + y for x, y in values)
    radius = 4 * len(values) * error
    a, b = data
    require(a > 0 and t > radius, "Nonpositive time")
    e = (-energy) ** 3
    require(a * a <= (t - radius) ** 2 * e and b * b >= (t + radius) ** 2 * e, "Period")
    return data


def load(source: Sources, measure=displacement):
    records, points, parents, modes = [], {}, {}, {}
    pindex = source.table("atlas/parents/summary.csv")
    for i, receipt in [(1, None)] + [(int(r["sofia_row"]), r) for r in pindex]:
        file = "atlas/" + ("controls" if i == 1 else "parents") + f"/S{i:04d}.json"
        data = source.obj(file)
        if receipt:
            require(source.hashes[file] == receipt["sha256"], "Parent digest")
        require(i not in parents and data["status"] == "local_interval_inclusion", "Parent")
        require(data["result"]["full_period_is_least"] is True, "Unknown parent period")
        base = interval(*map(Q, data["result"]["enclosures"]["T_star"]))
        require(base[0] > 0, "Parent period")
        parents[i] = base, data["inputs"]
    book = source.obj("data/intervals.json")
    den = int(book["denominator"])
    for obj in book["orbits"]:
        name = obj["id"]
        m, ell, branch = map(int, name.split("_"))
        require(name == f"{m}_{ell}_{branch}" and 0 < ell < m and branch == 1, "Legacy name")
        proof = source.obj(f"data/solutions/{name}.json.gz")
        require(
            proof["id"] == name and m == obj["m"] and obj["row"] == proof["row"],
            "A01 row mismatch",
        )
        level = proof["levels"][-1]
        scale = 1 << level["bits"]
        nodes = level["adjusted"]
        require(len(nodes) == m and len(obj["phases"]) == 2, "A01 dimensions")
        err = Q(int(level["error"]), scale)
        positions = [(Q(row[0], scale), Q(row[1], scale)) for row in nodes]
        durations = [(Q(row[4], scale), Q(row[5], scale)) for row in nodes]
        require({str(r["phase"]) for r in obj["phases"]} == {"0", "1/2"}, "A01 phases")
        require(obj["phases"][0]["T_star"] == obj["phases"][1]["T_star"], "A01 periods")
        for phase in obj["phases"]:
            row = phase["T_star"]
            t = interval(Q(int(row["lo_num"]), den), Q(int(row["hi_num"]), den))
            key = name + "/" + str(phase["phase"])
            require(key not in points, "Duplicate phase")
            x, y = (phase[z]["rounded"] for z in ("x", "y"))
            limits = []
            for field in ("x", "y"):
                cell = phase[field]
                limits.extend(
                    (PLANE * int(cell["lo_num"]) // den, -(-PLANE * int(cell["hi_num"]) // den))
                )
            points[key] = bind_point(tuple(limits), rounded_box(x, y))
            node_period(t, durations, err, Q(proof["base"]["E"], 1 << 197))
        records.append(
            Record(name, 1, m, ell, branch, t, parents[1][0], measure(positions, err))
        )
    atlas_points = {}
    index = source.table("atlas/inputs.csv")
    for row, raw in zip(index, source.raw("atlas/candidates.jsonl").splitlines(), strict=True):
        record = parse(raw)
        name = record["id"]
        p, m, ell, branch = (int(row[k]) for k in ("parent_row", "m", "ell", "sign"))
        require(name == row["id"] == f"S{p:04d}_{m}_{ell}_{branch}" and p > 1, "Atlas ID")
        require(branch in (-1, 1) and 0 < ell < m and math.gcd(m, ell) == 1, "Phase")
        require(record["seed"] == {k: float(v) for k, v in parents[p][1].items()}, "Wrong seed")
        require((record["m"], record["ell"], record["sign"]) == (m, ell, branch), "Wrong phase")
        require(record["masses"] == [1, 1, 1], "Unit masses required")
        coeff = tuple(float(record["diagnostics"][x]) for x in ("theta", "beta"))
        require(modes.setdefault(p, coeff) == coeff and all(map(math.isfinite, coeff)), "Modes")
        packet = source.obj(f"atlas/proofs/{name}.json.gz")
        require(
            packet["id"] == name
            and packet["input_sha256"] == row["sha256"] == hashlib.sha256(raw).hexdigest(),
            "Atlas digest",
        )
        w = packet["witness"]
        require(w["status"] == "local_inclusion" and len(w["center"]) == m, "Atlas proof")
        require(len(w["legs"]) == 2 * m, "Missing flight")
        for b, leg in enumerate((w["legs"][0], w["legs"][-1])):
            atlas_points[name + "/" + str(b)] = phase_box(leg["brake"])
        err = dyadic(w["post_radius"])
        require(0 <= err < Q(1, 1 << w["radius_exponent"]), "Invalid atlas radius")
        pos = [(dyadic(a), dyadic(b)) for a, b, *_ in w["center"]]
        durations = [(dyadic(x), dyadic(y)) for *_, x, y in w["center"]]
        t = interval(*map(dyadic, w["T_star"]))
        node_period(t, durations, err, dyadic(w["energy"]))
        offset = measure(pos, err)
        for case in ("", ".second"):
            extra = source.root / f"atlas/controls/period-pair/{name}{case}.json"
            if not extra.is_file():
                continue
            high = source.obj(extra.relative_to(source.root).as_posix())
            require(high["energy"] == w["energy"], "Different refined energy")
            high_radius = Q(1, 1 << high["radius_exponent"])
            movement = max(
                abs(dyadic(x) - dyadic(y))
                for old, new in zip(w["center"], high["center"], strict=True)
                for x, y in zip(old, new, strict=True)
            )
            require(movement + high_radius < Q(1, 1 << w["radius_exponent"]), "Not nested")
            tight = interval(*map(dyadic, high["T_star"]))
            sub = dyadic(high["post_radius"])
            require(
                0 <= sub < high_radius and high["status"] == "local_inclusion", "Refinement"
            )
            node_period(
                tight,
                [(dyadic(x), dyadic(y)) for *_, x, y in high["center"]],
                sub,
                dyadic(w["energy"]),
            )
            t = interval(max(t[0], tight[0]), min(t[1], tight[1]))
            high_offset = measure([(dyadic(a), dyadic(b)) for a, b, *_ in high["center"]], sub)
            offset = interval(max(offset[0], high_offset[0]), min(offset[1], high_offset[1]))
        records.append(Record(name, p, m, ell, branch, t, parents[p][0], offset))
    atlas = {r.name for r in records if r.parent != 1}
    required = {f"{k}/{i}" for k in atlas for i in (0, 1)}
    for phase in source.table("atlas/phases.csv"):
        key = phase["id"] + "/" + phase["brake"]
        require(key in required and key not in points, "Invalid phase")
        required.remove(key)
        points[key] = bind_point(atlas_points[key], rounded_box(phase["x"], phase["y"]))
    require(
        not required and len(set(r.name for r in records)) == len(records),
        "Missing or duplicated data",
    )
    require(
        len(book["orbits"]) == len(index) == 100 and len(parents) == 27 and len(points) == 400,
        "Expected two sets of 100 and 27 parents",
    )
    require(set(modes) == set(parents) - {1}, "Parent assignment")
    return records, points, parents, modes


def rationals(row):
    return dict(
        id=row.name,
        parent=row.parent,
        m=row.m,
        ell=row.ell,
        sign=row.branch,
        T_star=list(map(str, row.period)),
        parent_period=list(map(str, row.base_period)),
        mean_offset_squared=list(map(str, row.offset)),
        period_shift=list(map(str, row.shift)),
    )


def classify(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row.parent].append(row)
    pairs = []
    for p, group in sorted(groups.items()):
        for a, b in combinations(group, 2):
            pairs.append(
                dict(
                    parent=p,
                    first=a.name,
                    second=b.name,
                    phase="different" if a.phase != b.phase else "equal",
                    order=compare(a, b),
                )
            )
    stats = {}
    for scope, kids in (
        ("A01", [r for r in rows if r.parent == 1]),
        ("atlas", [r for r in rows if r.parent != 1]),
    ):
        selected = [q for q in pairs if (q["parent"] == 1) == (scope == "A01")]
        stats[scope] = dict(
            rows=len(kids),
            positive=sum(sign(r.shift) == 1 for r in kids),
            negative=sum(sign(r.shift) == -1 for r in kids),
            unresolved=sum(sign(r.shift) == 0 for r in kids),
            different_fraction_parents=len(
                {q["parent"] for q in selected if q["phase"] == "different"}
            ),
            different_fraction=dict(
                Counter(q["order"] for q in selected if q["phase"] == "different")
            ),
            equal_fraction=dict(Counter(q["order"] for q in selected if q["phase"] == "equal")),
        )
    return stats, pairs


def pair_ratio(a, b):
    """m times the relative period splitting divided by the relative offset splitting."""
    require(
        a.m == b.m
        and a.ell == b.ell
        and a.branch == -b.branch
        and a.parent == b.parent
        and a.base_period == b.base_period,
        "Not a sign pair",
    )
    u, v = a.period
    x, y = b.period
    ra, rb = a.offset
    rc, rd = b.offset
    p, q = a.base_period
    lower, h = absolute((u - y, v - x))
    c, d = absolute((u + x - 2 * a.m * q, v + y - 2 * a.m * p))
    g, k = absolute((ra - rd, rb - rc))
    if g == 0 or c == 0:
        return None
    return interval(a.m * lower * (ra + rc) / (d * k), a.m * h * (rb + rd) / (c * g))


def additional_pair(source, parents):
    """A separate five-node control that never enters the atlas counts."""
    rows = []
    for i, raw in enumerate(source.raw("examples/validation/pair.jsonl").splitlines(), 1):
        record = parse(raw)
        cert = source.obj(f"examples/validation/row-{i}.json")
        require(
            cert["input_sha256"] == hashlib.sha256(raw.strip()).hexdigest()
            and cert["status"] == "local_interval_inclusion",
            "Wrong extra control",
        )
        require(
            record["m"] == 5 and record["ell"] == 2 and record["sign"] in (1, -1),
            "Control phase",
        )
        require(
            record["seed"] == {k: float(v) for k, v in parents[68][1].items()}, "Control parent"
        )
        den = int(cert["bounds"]["denominator"])
        require(den == 1 << 197, "Control scale")
        err = Q(cert["posterior_radius"], den)
        require(0 <= err < Q(cert["box_radius"], den), "Control radius")
        nodes = cert["centre"]["X"]
        pos = [(Q(a, den), Q(b, den)) for a, b, *_ in nodes]
        time = [(Q(a, den), Q(b, den)) for *_, a, b in nodes]
        require(len(nodes) == 5, "Control nodes")
        t = interval(*(Q(v, den) for v in cert["bounds"]["T_star"]))
        node_period(t, time, err, Q(cert["centre"]["E"], den))
        rows.append(
            Record(
                record["id"],
                68,
                5,
                2,
                record["sign"],
                t,
                parents[68][0],
                displacement(pos, err),
            )
        )
    require(len(rows) == 2, "Two controls required")
    return rows
