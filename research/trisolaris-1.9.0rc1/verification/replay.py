"""Verify one catalogue entry from fresh or archived interval enclosures."""

import argparse
import gzip
import hashlib
import json
import os
from itertools import permutations
from pathlib import Path
from zipfile import BadZipFile, ZipFile

from catalogue import DATA, check_catalogue, load
from flows import enclose
from geometry import S, ceiling, require, reversal, shape


def crossing_word(arcs):
    swap = str.maketrans("12", "21")
    parts = []
    for i in range(0, len(arcs), 2):
        text = arcs[i][::-1] + "3" + arcs[i + 1].translate(swap)
        parts.append(text.translate(swap) if i % 4 else text)
    word = "".join(parts)
    return min(
        w.translate(str.maketrans("123", "".join(order)))
        for order in permutations("123")
        for w in (word, word[::-1])
    )


def validate_packets(packet, record):
    """Check dimensions, endpoint consistency and the canonical packet digest."""
    size = 2 * len(record["base"]["X"])

    def check(rows, width, offset):
        require(len(rows) == size, "Flight count mismatch")
        for r in rows:
            require(
                len(r) == width and all(type(x) is int for x in r),
                "Malformed flight packet",
            )
            require(min(r[offset + 1 :: 2]) >= 0, "Negative error radius")
            if offset:
                require(min(r[:2]) > 0, "Bad step count or distance bound")

    check(packet["box"], 110, 2)
    check(packet["point"], 38, 2)
    check(packet["sharp"]["jacobian"], 78, 2)
    for label in ("fine", "deep", "sharp"):
        check(packet[label]["chart"], 20, 0)
    require(
        min(x[1] for x in packet["box"]) == record["initial_clearance_squared_numerator"],
        "Distance mismatch",
    )
    arcs = packet["crossings"]
    require(
        len(arcs) == size and all(set(w) <= set("123") for w in arcs),
        "Invalid crossing labels",
    )
    require(crossing_word(arcs) == record["word"], "Crossing sequence mismatch")
    for b, p in zip(packet["box"], packet["point"]):
        for j in range(2, 18, 2):
            require(abs(b[j] - p[j]) <= b[j + 1] + p[j + 1], "Disjoint endpoint states")
    encoded = json.dumps(
        packet, separators=(",", ":"), sort_keys=True, allow_nan=False
    ).encode()
    require(
        hashlib.sha256(encoded).hexdigest() == record["packet_sha256"],
        "Packet digest mismatch. Check the compiler, arithmetic and inputs before interpreting the result.",
    )


def translated(chart, jacobian, evaluation, adjusted):
    """Enclose F(c)+A(y-c) with A ranging over the supplied derivative intervals."""
    result = []
    for i, (value, deriv) in enumerate(zip(chart, jacobian, strict=True)):
        shift = [adjusted[i // 2][j] - evaluation[i // 2][j] for j in (0, 1, 2, 3, 4 + i % 2)]
        v = value.copy()
        for field in range(5):
            k = 20 + 12 * field
            mid = deriv[k : k + 10 : 2]
            rad = deriv[k + 1 : k + 11 : 2]
            v[4 * field] += sum(a * b for a, b in zip(mid, shift)) // S
            v[4 * field + 1] += 1 + ceiling(sum(a * abs(b) for a, b in zip(rad, shift)), S)
        result.append(v)
    return result


def verify(orbit, record, packet):
    from contraction import bound

    validate_packets(packet, record)
    root = record["base"]
    box = packet["box"]
    radius, _ = bound(box, [p[18:] for p in packet["point"]], 197)
    require(radius < record["radius"], "Base inclusion failed")
    if orbit["symmetry"] == "equal_by_reversal":
        reversal(root, radius, record["radius"])

    evaluation = record["first_evaluation"]
    for name, witness in zip(("fine", "deep", "sharp"), record["levels"], strict=True):
        bits = witness["bits"]
        adjusted = witness["adjusted"]
        if name == "sharp":
            box = packet[name]["jacobian"]
            evaluation = [[x << 112 for x in node] for node in evaluation]
            # The derivative kernel rounds the deep posterior up on the 165-bit grid.
            # check_catalogue already verifies nesting of all adjusted boxes.
        values = translated(packet[name]["chart"], box, evaluation, adjusted)
        radius, test = bound(box, values, bits)
        require(
            radius <= int(witness["error"]),
            f"{name}: unable to reproduce the claimed radius",
        )
        require(
            test == witness["contraction"],
            f"{name}: different integer preconditioner or bounds",
        )
        evaluation = adjusted

    for i, phase in zip((0, -1), orbit["phases"], strict=True):
        sign = -1 if i and orbit["m"] % 2 else 1
        sides, order, reflect = shape(box[i], values[i], radius, sign, bits)
        require(
            order == phase["body_order"] and reflect == phase["reflect_y"],
            "Label mismatch",
        )
        require(
            sides == [list(map(int, s)) for s in phase["sides_num"]],
            "Brake shape mismatch",
        )


def main():
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = "1"
    parser = argparse.ArgumentParser(
        description=__doc__, epilog="AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2"
    )
    parser.add_argument("row", type=int, help="Catalogue row, 1 through 100")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--integrate",
        action="store_true",
        help="Recompute the flights using the compiled kernels",
    )
    source.add_argument(
        "--packets", type=Path, help="Read a cached packet from the optional ZIP"
    )
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    if not 1 <= args.row <= 100 or not 1 <= args.workers <= 32:
        parser.error("Invalid row or worker count")
    check_catalogue()
    orbit = load(DATA / "intervals.json")["orbits"][args.row - 1]
    filename = orbit["id"] + ".json.gz"
    record = load(DATA / "solutions" / filename)
    if args.integrate:
        packet = enclose(record, args.workers)
    else:
        with ZipFile(args.packets) as z:
            packet = json.loads(gzip.decompress(z.read("packets/" + filename)))
    verify(orbit, record, packet)
    mode = "fresh integration" if args.integrate else "cached enclosures"
    print(
        f"{orbit['id']} passed ({mode}). Base inclusion, three refinements and both brake phases checked."
    )


if __name__ == "__main__":
    try:
        main()
    except (ArithmeticError, BadZipFile, OSError, RuntimeError, KeyError, ValueError) as exc:
        raise SystemExit(f"Verification failed: {exc}") from exc
