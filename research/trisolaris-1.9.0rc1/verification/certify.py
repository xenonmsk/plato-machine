"""Enclose a local periodic brake solution near one submitted shooting candidate."""

import argparse
import hashlib
import json
import os
import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = "1"

from binding import bind
from catalogue import DATA, check_catalogue, load, unique_object
from contraction import bound
from geometry import S, require
from shooting import METHODS, RADIUS, enclosures, polish, radius_for, scaled

CREDIT = "AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2"


def encode(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def number(x):
    require(type(x) in (str, int, Decimal, float), "Expected decimal number")
    a = Decimal(str(x))
    require(a.is_finite() and -400 <= a.adjusted() <= 100, "Number outside supported range")
    return a


def validate(record):
    require(
        isinstance(record, dict) and "arcs" in record,
        "Supply one shooting candidate. For a compatible start use trisolaris prepare.",
    )
    supported = {
        "id",
        "status",
        "m",
        "ell",
        "sign",
        "seed",
        "k",
        "diagnostics",
        "masses",
        "G",
        "energy",
        "q0",
        "q_stop",
        "T",
        "Ts",
        "arcs",
        "velocities_at_both",
        "syzygy",
        "normalization",
    }
    require(not (record.keys() - supported), "Unknown field in shooting record")
    require(record.get("status", "numerical") == "numerical", "Expected a numerical candidate")
    require(number(record.get("G", 1)) == 1, "Unit gravitational constant required")
    rows = record["arcs"]
    require(type(rows) is list and 1 <= len(rows) < 20000, "Invalid arc count")
    require(type(record["m"]) is int and len(rows) == record["m"], "Node count mismatch")
    masses = record["masses"]
    require(
        isinstance(masses, list) and [number(x) for x in masses] == [1, 1, 1],
        "Unit masses required",
    )
    for name in ("q0", "q_stop", "velocities_at_both"):
        vectors = record[name]
        require(isinstance(vectors, list) and len(vectors) == 3, f"Invalid {name}")
        for pair in vectors:
            require(isinstance(pair, list) and len(pair) == 2, f"Invalid {name}")
            xy = [number(x) for x in pair]
            if name == "velocities_at_both":
                require(xy == [0, 0], "Expected rest at both ends")
    require(number(record["energy"]) < 0 and number(record["T"]) > 0, "Energy or period sign")
    if "Ts" in record:
        require(number(record["Ts"]) > 0, "Invalid invariant period")
    energy = Fraction(number(record["energy"]))
    for row in rows:
        require(isinstance(row, list) and len(row) == 6, "Six numbers per node required")
        a, b, u, v, left, right = (Fraction(number(x)) for x in row)
        require(a < -a - b < b and left > 0 and right > 0, "Invalid node or duration")
        w = -(2 * a + b) * v / (a + 2 * b)
        potential = 1 / (b - a) + 1 / (-2 * a - b) + 1 / (a + 2 * b)
        require(
            4 * (energy + potential) > 3 * u * u + 4 * (v * v + v * w + w * w),
            "Velocity branch is undefined at the submitted node",
        )
    # Fraction conversions below are exact even for decimals with more than 28 digits.
    t = 2 * sum(scaled(a[4]) + scaled(a[5]) for a in rows)
    require(abs(t - scaled(record["T"])) * 10**6 < t, "Inconsistent submitted durations")


def validate_root(root, record, radius=RADIUS):
    nodes = root["X"]
    require(
        type(root["E"]) is int and root["E"] < 0 and root["E"] % 2**96 == 0,
        "Invalid energy grid",
    )
    require(type(nodes) is list and len(nodes) == len(record["arcs"]), "Wrong root dimensions")
    require(root["E"] == int(scaled(record["energy"]) / 2**96) << 96, "Wrong energy")

    for x in nodes:
        require(
            type(x) is list and len(x) == 6 and all(type(a) is int for a in x),
            "Invalid dyadic centre",
        )
        a, b, _, _, left, right = x
        require(
            min(-2 * a - b, a + 2 * b) > 3 * radius and min(left, right) > radius,
            "Euler ordering or positive time not established",
        )


def check_packet(packet, count, method):
    box, point, words = (packet[key] for key in ("box", "point", "crossings"))
    require(len(box) == len(point) == len(words) == count, "Flight count mismatch")
    for b, p, word in zip(box, point, words, strict=True):
        require(
            len(b) == (110 if method == "direct" else 78) and len(p) == 38,
            "Invalid packet dimensions",
        )
        for row in (b, p):
            require(
                all(type(x) is int for x in row) and min(row[:2]) > 0 and min(row[3::2]) >= 0,
                "Invalid flight bound",
            )
        for j in range(2, 18, 2):
            require(abs(b[j] - p[j]) <= b[j + 1] + p[j + 1], "Disjoint state enclosures")
        require(isinstance(word, str) and set(word) <= set("123"), "Invalid crossing label")
    swap = str.maketrans("12", "21")
    parts = []
    for j in range(0, count, 2):
        text = words[j][::-1] + "3" + words[j + 1].translate(swap)
        parts.append(text.translate(swap) if j % 4 else text)
    half = "".join(parts)
    return half + half[::-1]


def certify(record, fingerprint, method, workers, replay=None):
    validate(record)
    if replay is not None:
        require(replay["input_sha256"] == fingerprint, "Different candidate input")
        root = replay["centre"]
    else:
        root = polish(record, workers, method)
    validate_root(root, record, radius_for(method))
    packet = enclosures(root, workers, method)
    word = check_packet(packet, 2 * len(root["X"]), method)
    if "syzygy" in record:
        require(record["syzygy"] == word, "Syzygy word mismatch")
    radius, test = bound(packet["box"], [x[18:] for x in packet["point"]], 197)
    require(0 <= radius < radius_for(method), "Strict inclusion failed")
    result = dict(
        format="trisolaris.local.v1",
        status="local_interval_inclusion",
        input_sha256=fingerprint,
        packet_sha256=digest(encode(packet)),
        method=method,
        centre=root,
        box_radius=radius_for(method),
        posterior_radius=radius,
        contraction=test,
        bounds=bind(record, root, packet["box"], radius),
        syzygy=word,
    )
    if replay is not None:
        require(encode(result) == encode(replay), "Recomputed certificate differs")
    return result


def compare(bounds):
    """Exact period separation, conditional on the archived enclosures."""
    check_catalogue()
    table = load(DATA / "intervals.json")
    scale = int(table["denominator"])
    low, high = bounds["T_star"]
    overlap = []
    for orbit in table["orbits"]:
        p = orbit["phases"][0]["T_star"]
        if low * scale <= int(p["hi_num"]) * S and int(p["lo_num"]) * S <= high * scale:
            overlap.append(orbit["id"])
    return dict(separated_by_period=len(table["orbits"]) - len(overlap), unresolved=overlap)


def main():
    parser = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    parser.add_argument("candidate", type=Path, help="One JSON candidate or a JSONL file")
    parser.add_argument("--row", type=int, help="Select a physical line, starting at 1")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--method", choices=METHODS, help="Default is direct")
    parser.add_argument(
        "--compare", action="store_true", help="Test period separation from the 100 entries"
    )
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("-o", "--output", type=Path, help="New certificate file")
    mode.add_argument("--replay", type=Path, help="Reintegrate from a saved centre")
    args = parser.parse_args()
    if not 1 <= args.workers <= 32 or (args.row is not None and args.row < 1):
        parser.error("Invalid row or worker count")
    if args.output and args.output.exists():
        raise FileExistsError(f"Output already exists: {args.output}")
    if args.row is None:
        raw = args.candidate.read_bytes().strip()
    else:
        with args.candidate.open("rb") as source:
            raw = next((a.strip() for i, a in enumerate(source, 1) if i == args.row), b"")
    require(raw, "No candidate at this location")
    record = json.loads(raw, object_pairs_hook=unique_object, parse_float=Decimal)
    replay = load(args.replay) if args.replay else None
    if args.replay:
        require(isinstance(replay, dict), "Expected a certificate object")
        require(not args.method or args.method == replay["method"], "Method mismatch")
    method = replay["method"] if args.replay else args.method or "direct"
    result = certify(record, digest(raw), method, args.workers, replay)
    summary = dict(
        status=result["status"],
        method=method,
        replayed=bool(args.replay),
        T_star_approx=result["bounds"]["T_star"][0] / S,
        posterior_radius_approx=result["posterior_radius"] / S,
    )
    if args.compare:
        summary["catalogue"] = compare(result["bounds"])
    if args.output:
        with args.output.open("xb") as output:
            output.write(encode(result) + b"\n")
    print(json.dumps(summary, allow_nan=False))


if __name__ == "__main__":
    try:
        main()
    except (
        ArithmeticError,
        RuntimeError,
        OSError,
        KeyError,
        IndexError,
        TypeError,
        ValueError,
    ) as exc:
        print(f"Inconclusive: {exc}", file=sys.stderr)
        sys.exit(1)
