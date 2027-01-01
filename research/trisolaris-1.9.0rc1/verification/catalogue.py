"""Check the fixed 100-orbit catalogue with integer arithmetic, without integrating.

The bounds in the solution files are inputs here. Replaying the flow enclosures
and computing the contraction numerators require separate checks.
"""

import argparse
import csv
import gzip
import hashlib
import json
import re
import zlib
from collections import Counter
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
FIELDS = ("x", "y", "T_free", "T_star")
COLUMNS = [
    "row",
    "id",
    "phase",
    "symmetry",
    "body_order",
    "reflect_y",
    *FIELDS,
    *(f"{k}_places" for k in FIELDS),
    *(f"{k}_significant" for k in FIELDS),
]
S = 1 << 197
H = 1 << 392
# Canonical JSON for the interval table followed by the decompressed solutions
# in row order. This also detects changes to fields not determined by the CSV.
CATALOGUE_SHA256 = "b4270c1996fe9882532ac3f008479969c21718660de35d908ab999ef50598c56"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def unique_object(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "duplicate JSON key")
    return obj


def load(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as f:
        return json.load(f, object_pairs_hook=unique_object)


def update_digest(digest, obj):
    data = json.dumps(obj, allow_nan=False, sort_keys=True, separators=(",", ":"))
    digest.update(data.encode("ascii") + b"\n")


def ceil_div(a, b):
    return -(-a // b)


def gap(x, y):
    """Strictly positive exactly when the closed intervals are disjoint."""
    return max(x[0] - y[1], y[0] - x[1])


def rounding(pair):
    """Find the first decimal place where the rounded endpoints disagree."""
    lo, hi = pair
    require(0 < lo < hi, "invalid interval")
    exponent = 0
    scaled_lo, scaled_hi, unit = lo, hi, H
    while scaled_lo < unit:
        scaled_lo *= 10
        scaled_hi *= 10
        exponent -= 1
    while scaled_lo >= 10 * unit:
        unit *= 10
        exponent += 1
    require(scaled_hi < 10 * unit, "interval crosses a power of ten")

    # One grid unit is larger than 10^-120, so agreement must end by then.
    places = -1
    for n in range(-max(0, exponent), 121):
        den = H * 10 ** max(0, -n)
        factor = 2 * 10 ** max(0, n)
        q = (factor * lo + den) // (2 * den)
        if q != (factor * hi + den) // (2 * den):
            break
        places, value = n, q
    require(places >= 1, "no common decimal rounding")
    whole, fraction = divmod(value, 10**places)
    return f"{whole}.{fraction:0{places}d}", places, places + exponent + 1


def phase_record(orbit, phase, label, t_star):
    require(phase["phase"] == label, "wrong phase order")
    order = phase["body_order"]
    require(sorted(order) == [1, 2, 3] and type(phase["reflect_y"]) is bool, "invalid labels")
    (a, A), (b, B) = [tuple(map(int, pair)) for pair in phase["sides_num"]]
    require(0 < a <= A < b <= B < H, "invalid normalized sides")

    # The unit base joins (-1/2, 0) and (1/2, 0). The shorter distance
    # to a base endpoint is a, so 2x = b^2 - a^2 in normalized units.
    x = (b * b - A * A) // (2 * H), ceil_div(B * B - a * a, 2 * H)
    require(0 < x[0] <= x[1] < H // 2, "invalid x")
    y = isqrt(a * a - (H // 2 - x[0]) ** 2), isqrt(A * A - (H // 2 - x[1]) ** 2) + 1
    require(y[0] > 0 and (x[1] + H // 2) ** 2 + y[1] ** 2 < H * H, "invalid triangle")

    # At a brake, |E_free| = 1 + 1/a + 1/b and T_free = T_star / |E_free|^(3/2).
    e = H + H * H // A + H * H // B
    E = H + ceil_div(H * H, a) + ceil_div(H * H, b)
    period = (
        t_star[0] * H * H // (isqrt(E**3 * H) + 1),
        ceil_div(t_star[1] * H * H, isqrt(e**3 * H)),
    )
    intervals = (x, y, period, t_star)
    for key, pair in zip(FIELDS, intervals):
        cell = phase[key]
        require(
            (str(pair[0]), str(pair[1])) == (cell["lo_num"], cell["hi_num"]),
            f"{label} phase {key} bounds disagree",
        )
        require(
            rounding(pair)
            == (cell["rounded"], cell["decimal_places"], cell["significant_digits"]),
            f"{label} phase {key} rounding disagrees",
        )

    row = [
        orbit["row"],
        orbit["id"],
        label,
        orbit["symmetry"],
        "-".join(map(str, order)),
        int(phase["reflect_y"]),
    ]
    for prop in ("rounded", "decimal_places", "significant_digits"):
        row.extend(phase[k][prop] for k in FIELDS)
    return intervals, list(map(str, row))


def check_nodes(nodes, m, radius):
    require(len(nodes) == m, "wrong number of nodes")
    for node in nodes:
        require(len(node) == 6 and all(type(x) is int for x in node), "invalid node")
        a, b, _, _, t0, t1 = node
        require(min(-2 * a - b, a + 2 * b) > 3 * radius, "invalid Euler section")
        require(min(t0, t1) > radius, "nonpositive flight duration")


def displacement(previous, current, scale):
    return max(abs(y - x * scale) for a, b in zip(previous, current) for x, y in zip(a, b))


def solution_period(orbit, solution):
    """Reconstruct T_star from the last adjusted nodes and the original fixed energy."""
    m = orbit["m"]
    require(
        solution["id"] == orbit["id"] and solution["row"] == orbit["row"], "solution mismatch"
    )
    require(re.fullmatch("[0-9a-f]{64}", solution["packet_sha256"]), "invalid packet digest")
    require(solution["initial_clearance_squared_numerator"] > 0, "nonpositive clearance")
    block, half = solution["block"], solution["word"]
    require(block == "1231221321" and half + half[::-1] == block * m, "unexpected syzygy word")
    energy = solution["base"]["E"]
    require(type(energy) is int and energy < 0 and energy % (1 << 96) == 0, "invalid energy")
    nodes, error, bits = solution["base"]["X"], solution["radius"], 197
    require(error == (((S // 10**24) >> 96) << 96), "wrong base radius")
    check_nodes(nodes, m, error)
    first = solution["first_evaluation"]
    check_nodes(first, m, 0)
    require(
        displacement(nodes, first, 1 << 83) < (error << 83), "first evaluation outside base box"
    )

    levels = solution["levels"]
    require([v["bits"] for v in levels] == [280, 280, 392], "wrong refinement levels")
    for level in levels:
        old_nodes, old_error, scale = nodes, error, 1 << (level["bits"] - bits)
        nodes, bits = level["adjusted"], level["bits"]
        c = level["contraction"]
        d, f, r = c["denominator"], c["defect_num"], c["residual_num"]
        require(d == 1 << (bits + 80) and 0 <= f < d and r > 0, "invalid contraction")
        error = ceil_div(r << bits, d - f)
        require(str(error) == level["error"], "posterior radius mismatch")
        check_nodes(nodes, m, error)
        require(
            displacement(old_nodes, nodes, scale) + error <= old_error * scale,
            "adjusted enclosure outside predecessor",
        )

    # The duration sum spans half a period. There are two durations per node.
    t = 2 * sum(x[4] + x[5] for x in nodes)
    dt = 4 * m * error
    e = -energy * (H // S)
    return isqrt((t - dt) ** 2 * e**3 // H**3), isqrt((t + dt) ** 2 * e**3 // H**3) + 1


def check_csv(path, rows):
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f, strict=True)
        require(next(reader, None) == COLUMNS, f"{path.name}: incorrect header")
        for i, expected in enumerate(rows, start=2):
            require(
                next(reader, None) == expected, f"{path.name}: missing or inconsistent line {i}"
            )
        require(next(reader, None) is None, f"{path.name}: extra rows")


def check_catalogue(data=DATA):
    data = Path(data)
    table = load(data / "intervals.json")
    require(
        table["denominator"] == str(H) and len(table["orbits"]) == 100, "wrong scale or count"
    )
    digest = hashlib.sha256()
    update_digest(digest, table)
    files = set()
    periods, shapes = [], []
    starts, representatives = [], []
    classes = Counter()
    for i, orbit in enumerate(table["orbits"], 1):
        key, m = orbit["id"], orbit["m"]
        require(
            orbit["row"] == i and type(m) is int and 0 < m < 20000, f"row {i}: invalid index"
        )
        match = re.fullmatch(rf"{m}_([1-9][0-9]*)_1", key)
        require(match and gcd(m, int(match[1])) == 1, f"row {i}: invalid identifier")
        name = key + ".json.gz"
        require(name not in files, f"duplicate solution {key}")
        files.add(name)
        solution = load(data / "solutions" / name)
        update_digest(digest, solution)
        try:
            period = solution_period(orbit, solution)
            phases = orbit["phases"]
            require(len(phases) == 2, "expected both brakes")
            first, row0 = phase_record(orbit, phases[0], "0", period)
            other, row1 = phase_record(orbit, phases[1], "1/2", period)
            same = orbit["symmetry"] == "equal_by_reversal"
            require(
                orbit["symmetry"] in ("equal_by_reversal", "different_shapes")
                and orbit["distinct_starts"] == (1 if same else 2),
                "inconsistent phase count",
            )
            if same:
                require(
                    all(gap(a, b) <= 0 for a, b in zip(first, other)), "incompatible reversal"
                )
            else:
                require(
                    any(gap(a, b) > 0 for a, b in zip(first[:2], other[:2])),
                    "overlapping brakes",
                )
        except (KeyError, ValueError, TypeError, IndexError, ArithmeticError) as exc:
            raise ValueError(f"{key}: {exc}") from exc
        classes[orbit["symmetry"]] += 1
        periods.append(period)
        representatives.append(row0)
        starts.append(row0)
        shapes.append(first[:2])
        if not same:
            starts.append(row1)
            shapes.append(other[:2])

    require(
        files == {p.name for p in (data / "solutions").glob("*.json.gz")},
        "unexpected solution files",
    )
    require(classes == {"equal_by_reversal": 35, "different_shapes": 65}, "wrong class counts")
    check_csv(data / "orbits.csv", representatives)
    check_csv(data / "starts.csv", starts)
    period_gap = min(gap(a, b) for a, b in combinations(periods, 2))
    shape_gap = min(max(gap(x, y) for x, y in zip(a, b)) for a, b in combinations(shapes, 2))
    require(period_gap > 0 and shape_gap > 0, "overlapping periods or brake shapes")
    require(digest.hexdigest() == CATALOGUE_SHA256, "catalogue content digest mismatch")
    return period_gap, shape_gap


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, epilog="AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2"
    )
    parser.add_argument("--data", type=Path, default=DATA, help="catalogue directory")
    try:
        periods, starts = check_catalogue(parser.parse_args().data)
    except (
        OSError,
        EOFError,
        ValueError,
        KeyError,
        TypeError,
        IndexError,
        ArithmeticError,
        csv.Error,
        zlib.error,
    ) as exc:
        parser.exit(1, f"catalogue check failed: {exc}\n")
    print("100 orbits, 165 distinct starts, 200 brake phases, 100 solution files")
    print(
        f"4,950 period pairs and 13,530 start pairs separated "
        f"(minimum gaps {periods / H:.10g} and {starts / H:.10g})"
    )
    print("Checked stored data and rounding. No flow integration performed.")


if __name__ == "__main__":
    main()
