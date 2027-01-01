"""Check labelled syzygies next to both brakes or convert dimensionless periods."""

import argparse
import gzip
import json
import zlib
from decimal import Decimal
from fractions import Fraction
from math import isqrt
from pathlib import Path
from zipfile import BadZipFile, ZipFile

from catalogue import (
    DATA,
    H,
    check_catalogue,
    load,
    phase_record,
    require,
    solution_period,
    unique_object,
)
from geometry import shape
from replay import translated, validate_packets

CREDIT = "AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2"
EXAMPLES = DATA.parent / "examples"
SOURCES = (
    ("validation/pair.jsonl", "validation/row-1.json"),
    ("validation/pair.jsonl", "validation/row-2.json"),
    ("encounters/candidates.jsonl", "encounters/grid.cert.json"),
    ("encounters/candidates.jsonl", "encounters/s60.cert.json"),
    ("narrow/candidate.jsonl", "narrow/local.cert.json"),
)
UNITS = ("energy", "crossing")


def period_bounds(lo, hi, source, target, places):
    """Convert a closed rational interval and round outwards using integers only."""
    require((source, target) in (UNITS, UNITS[::-1]), "Choose two different period units")
    require(type(places) is int and 0 <= places <= 150, "Use 0 to 150 decimal places")
    require(
        all(type(x) in (Fraction, int) for x in (lo, hi)) and 0 < lo <= hi,
        "Expected a positive, ordered rational interval",
    )
    # T / tau = T |E|^(3/2) sqrt(8/243) for three unit masses and G = 1.
    factor = Fraction(8, 243) if source == "energy" else Fraction(243, 8)
    scale = 10**places

    def convert(x, upward):
        square = (x * scale) ** 2 * factor
        z = isqrt(square.numerator // square.denominator)
        if upward and z * z * square.denominator < square.numerator:
            z += 1
        whole, fraction = divmod(z, scale)
        return f"{whole}.{fraction:0{places}d}" if places else str(whole)

    return dict(source=source, target=target, lower=convert(lo, False), upper=convert(hi, True))


def decimal_value(text):
    x = Decimal(text)
    require(
        x.is_finite() and x > 0 and -400 <= x.adjusted() <= 400,
        "Expected a finite positive period in decimal notation",
    )
    return Fraction(x)


def raw_half(crossings, m):
    """Assemble chronological flight labels in the frame of the first node."""
    require(
        type(m) is int and m > 0 and isinstance(crossings, list) and len(crossings) == 2 * m,
        "Invalid crossing count",
    )
    require(
        all(isinstance(s, str) and not set(s) - set("123") for s in crossings),
        "Unknown syzygy symbol",
    )
    swap = str.maketrans("12", "21")
    pieces = []
    for j in range(m):
        left, right = crossings[2 * j : 2 * j + 2]
        # Left flights run backwards in physical time. The frame changes
        # on alternating sides. At every Euler node label 3 is in the middle.
        if j % 2:
            left = left.translate(swap)
        else:
            right = right.translate(swap)
        pieces.extend((left[::-1], "3", right))
    return "".join(pieces)


def predicted(phase):
    """Use the body opposite the longest side, retaining internal labels."""
    order = phase["body_order"]
    require(
        isinstance(order, list)
        and all(type(i) is int for i in order)
        and sorted(order) == [1, 2, 3],
        "Unresolved body order",
    )
    (a, A), (b, B) = [tuple(map(int, pair)) for pair in phase["sides_num"]]
    require(
        0 < a <= A < b <= B < H
        and a + b > H
        and int(phase["y"]["lo_num"]) > 0
        and type(phase["reflect_y"]) is bool,
        "Expected a resolved, noncollinear scalene brake",
    )
    return str(order[-1])


def check_ends(label, phases, half, period, places):
    require([p["phase"] for p in phases] == ["0", "1/2"], "Unexpected brake phases")
    require(
        isinstance(half, str) and half and not set(half) - set("123"),
        "Expected a labelled half-period word",
    )
    expected = "".join(map(predicted, phases))
    actual = half[0] + half[-1]
    require(
        actual == expected, f"{label}: expected middle bodies {expected}, observed {actual}"
    )
    return dict(
        id=label,
        expected=expected,
        observed=actual,
        half_length=len(half),
        period=period_bounds(
            Fraction(period[0], H), Fraction(period[1], H), "energy", "crossing", places
        ),
    )


def archived(orbit, record, packet, places):
    """Check packet identity, then recover the label order at both stored brakes."""
    period = solution_period(orbit, record)
    half = raw_half(packet["crossings"], orbit["m"])
    validate_packets(packet, record)
    phases = orbit["phases"]
    for p, phase in zip(phases, ("0", "1/2"), strict=True):
        phase_record(orbit, p, phase, period)

    # Use stored bounds from the last refinement. Only the two endpoint
    # flights are needed. The second brake carries a swap for odd m.
    prior, last = record["levels"][-2:]
    sharp = packet["sharp"]
    for i, p in zip((0, -1), phases, strict=True):
        derivative = sharp["jacobian"][i]
        start = [x << (last["bits"] - prior["bits"]) for x in prior["adjusted"][i]]
        # translated() indexes left and right by parity. Pass both sides
        # of this node so the correct duration coordinate is selected.
        span = slice(0, 2) if i == 0 else slice(-2, None)
        values = translated(
            sharp["chart"][span], sharp["jacobian"][span], [start], [last["adjusted"][i]]
        )
        sign = -1 if i and orbit["m"] % 2 else 1
        sides, order, reflect = shape(
            derivative, values[i], int(last["error"]), sign, last["bits"]
        )
        require(
            order == p["body_order"]
            and reflect == p["reflect_y"]
            and sides == [list(map(int, z)) for z in p["sides_num"]],
            "Packet and brake geometry disagree",
        )
    return check_ends(orbit["id"], phases, half, period, places)


def catalogue_rows(path, rows, places):
    if not rows:
        check_catalogue()
    table = load(DATA / "intervals.json")
    require(int(table["denominator"]) == H and len(table["orbits"]) == 100, "Unknown catalogue")
    selected = rows or range(1, 101)
    require(
        len(set(selected)) == len(selected) and all(1 <= r <= 100 for r in selected),
        "Select distinct catalogue rows 1 through 100",
    )
    with ZipFile(path) as z:
        for r in selected:
            orbit = table["orbits"][r - 1]
            require(orbit["row"] == r, "Catalogue row mismatch")
            key = orbit["id"] + ".json.gz"
            record = load(DATA / "solutions" / key)
            require(z.namelist().count("packets/" + key) == 1, "Missing or repeated packet")
            with z.open("packets/" + key) as raw, gzip.open(raw) as f:
                packet = json.load(f, object_pairs_hook=unique_object)
            yield archived(orbit, record, packet, places)


def local(candidate, certificate, places):
    # The compact witness carries the physical word and labelled disks.
    # Reuse the exporter's arithmetic checks, without running a flow.
    from export import _check_arithmetic, _inputs, _read_witness
    from freefall import normalize

    witness, _ = _read_witness(certificate)
    key = witness["input_sha256"]
    _, records = _inputs(candidate, {key})
    _, record = records[key]
    require(isinstance(record, dict) and "syzygy" in record, "Missing candidate syzygies")
    brakes, period = _check_arithmetic(record, witness)
    phases = [
        normalize(q, period, phase) for q, phase in zip(brakes, ("0", "1/2"), strict=True)
    ]
    word = witness["syzygy"]
    result = check_ends(record.get("id", key), phases, word[: len(word) // 2], period, places)
    result["input_sha256"] = key
    return result


def report(args):
    require(args.packets or args.examples or args.local, "Select at least one input")
    require(0 <= args.places <= 150, "Use 0 to 150 decimal places")
    require(args.packets or not args.rows, "--rows requires --packets")
    rows = list(catalogue_rows(args.packets, args.rows, args.places)) if args.packets else []
    n = len(rows)
    pairs = list(args.local)
    if args.examples:
        pairs.extend((EXAMPLES / c, EXAMPLES / w) for c, w in SOURCES)
    rows.extend(local(c, w, args.places) for c, w in pairs)
    require(
        len({r["input_sha256"] for r in rows[n:]}) == len(pairs), "Repeated local candidate"
    )
    result = dict(
        status="consistent_stored_labels",
        catalogue_rows=n,
        local_inputs=len(pairs),
        checked_phases=2 * len(rows),
        integrated=False,
    )
    if args.details:
        result["rows"] = rows
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    commands = parser.add_subparsers(dest="command", required=True)
    verify = commands.add_parser(
        "check", help="Check both terminal letters before canonicalization.", epilog=CREDIT
    )
    verify.add_argument(
        "--packets", type=Path, help="Original packet ZIP for the 100-row catalogue."
    )
    verify.add_argument(
        "--rows", nargs="+", type=int, help="One-based subset. Default is the entire catalogue."
    )
    verify.add_argument(
        "--examples", action="store_true", help="Include the five worked examples."
    )
    verify.add_argument(
        "--local",
        type=Path,
        nargs=2,
        metavar=("CANDIDATES", "CERTIFICATE"),
        action="append",
        default=[],
        help="Include an additional v1 witness. Repeatable.",
    )
    verify.add_argument(
        "--details",
        action="store_true",
        help="Report individual labels and crossing-time bounds.",
    )
    convert = commands.add_parser(
        "period", help="Convert a dimensionless period.", epilog=CREDIT
    )
    convert.add_argument("value", help="Exact decimal or lower endpoint")
    convert.add_argument("--upper", help="Upper endpoint for interval input")
    convert.add_argument("--from", dest="source", choices=UNITS, required=True)
    convert.add_argument("--to", dest="target", choices=UNITS, required=True)
    for sub in (verify, convert):
        sub.add_argument("--places", type=int, default=18, help="Decimal places, 0 to 150")
        sub.add_argument("-o", "--output", type=Path, help="New JSON file. Default is stdout.")
    args = parser.parse_args()
    if args.output and args.output.exists():
        raise FileExistsError(f"Output already exists: {args.output}")
    if args.command == "period":
        lo = decimal_value(args.value)
        hi = decimal_value(args.upper) if args.upper is not None else lo
        result = period_bounds(lo, hi, args.source, args.target, args.places)
    else:
        result = report(args)
    data = json.dumps(result, allow_nan=False, indent=2) + "\n"
    if args.output:
        with args.output.open("x", encoding="utf-8") as f:
            f.write(data)
    else:
        print(data, end="")


if __name__ == "__main__":
    try:
        main()
    except (
        ArithmeticError,
        BadZipFile,
        EOFError,
        OSError,
        IndexError,
        KeyError,
        TypeError,
        ValueError,
        zlib.error,
    ) as exc:
        raise SystemExit(f"Check failed: {exc}") from exc
