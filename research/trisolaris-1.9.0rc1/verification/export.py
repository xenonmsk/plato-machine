"""Normalize both brakes and compare local interval witnesses without merging solutions."""

import argparse
import csv
import hashlib
import io
import json
import os
import re
from decimal import Decimal
from fractions import Fraction
from itertools import combinations
from math import isqrt
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = "1"

from binding import Disk, distance, sides
from catalogue import (
    CATALOGUE_SHA256,
    COLUMNS,
    DATA,
    H,
    check_catalogue,
    load,
    unique_object,
)
from certify import CREDIT, certify, digest, encode, validate, validate_root
from freefall import compare, csv_row, normalize, printed_comparison, printed_rows, shape_gap
from geometry import S, ceiling, require, reversal
from shooting import METHODS, radius_for, scaled


def _invalid(value):
    raise ValueError(f"Unexpected number {value}")


def _integer_tree(value):
    if isinstance(value, list):
        return all(map(_integer_tree, value))
    if isinstance(value, dict):
        return all(map(_integer_tree, value.values()))
    return type(value) in (int, str)


def _read_witness(path):
    raw = path.read_bytes()
    w = json.loads(
        raw, object_pairs_hook=unique_object, parse_float=_invalid, parse_constant=_invalid
    )
    require(isinstance(w, dict) and _integer_tree(w), "Expected a local witness")
    require(
        w["format"] == "trisolaris.local.v1"
        and w["status"] == "local_interval_inclusion"
        and w["method"] in METHODS,
        "Unexpected witness format",
    )
    require(
        set(w)
        == {
            "format",
            "status",
            "input_sha256",
            "packet_sha256",
            "method",
            "centre",
            "box_radius",
            "posterior_radius",
            "contraction",
            "bounds",
            "syzygy",
        }
        and set(w["centre"]) == {"X", "E"}
        and set(w["contraction"]) == {"denominator", "defect_num", "residual_num"}
        and set(w["bounds"])
        == {
            "denominator",
            "T",
            "T_star",
            "normalized_sides",
            "labelled_brakes",
            "brake_distance_upper",
            "node_distance_upper",
            "clearance_lower",
        },
        "Unexpected certificate fields",
    )
    for key in ("input_sha256", "packet_sha256"):
        require(re.fullmatch("[0-9a-f]{64}", w[key]), f"Malformed {key}")
    return w, digest(raw)


def _inputs(path, wanted):
    """Use the exact line convention of certify.py, independently of identifiers."""
    fingerprint = hashlib.sha256()
    found = {}
    with path.open("rb") as source:
        rows = [source.read()] if path.suffix.lower() == ".json" else source
        for i, line in enumerate(rows, 1):
            fingerprint.update(line)
            key = digest(line.strip())
            if key in wanted:
                require(key not in found, "The same input bytes occur at multiple rows")
                obj = json.loads(
                    line.strip(),
                    object_pairs_hook=unique_object,
                    parse_float=Decimal,
                    parse_constant=_invalid,
                )
                found[key] = (i, obj)
    require(found.keys() == wanted, "No exact input match for a certificate")
    return fingerprint.hexdigest(), found


def _check_arithmetic(record, w):
    """Rebuild consequences of the stored contraction and endpoint disks."""
    validate(record)
    root = w["centre"]
    validate_root(root, record, radius_for(w["method"]))
    n = len(root["X"])
    word = w["syzygy"]
    require(
        isinstance(word, str)
        and not set(word) - set("123")
        and word == word[::-1]
        and len(word) % 2 == 0
        and word.count("3") >= 2 * n
        and record.get("syzygy", word) == word,
        "Invalid full syzygy word",
    )
    norm = w["contraction"]
    d, f, e = norm["denominator"], norm["defect_num"], norm["residual_num"]
    require(d == S << 80 and 0 <= f < d and e >= 0, "Invalid contraction bounds")
    rho = ceiling(e * S, d - f)
    radius = radius_for(w["method"])
    require(
        w["box_radius"] == radius and w["posterior_radius"] == rho < radius,
        "Invalid posterior radius",
    )
    b = w["bounds"]
    require(b["denominator"] == S and b["clearance_lower"] > 0, "Invalid scale or clearance")
    displacement = max(
        abs(x - scaled(y)) + rho
        for centre, node in zip(root["X"], record["arcs"], strict=True)
        for x, y in zip(centre, node, strict=True)
    )
    require(
        b["node_distance_upper"] == ceiling(displacement.numerator, displacement.denominator)
        and displacement * 10**6 < S,
        "Node distance mismatch",
    )
    for a, end, *_ in root["X"]:
        require(
            b["clearance_lower"] <= min(-2 * a - end, a + 2 * end) + 3 * rho,
            "Clearance exceeds an Euler separation",
        )

    energy = -root["E"]
    require(abs(energy + scaled(record["energy"])) * 10**14 <= S, "Energy mismatch")
    t = 2 * sum(x[4] + x[5] for x in root["X"])
    width = 4 * n * rho
    period = [t - width, t + width]
    ts = [isqrt(x * x * energy**3 // S**3) + i for i, x in enumerate(period)]
    require(
        b["T"] == period and b["T_star"] == ts and min(ts[0], period[0]) > 0,
        "Inconsistent period enclosure",
    )
    for key, pair in (("T", period), ("Ts", ts)):
        if key in record:
            require(
                max(abs(x - scaled(record[key])) for x in pair) * 10**7 < pair[0],
                "Submitted period mismatch",
            )

    brakes = []
    for i, name in enumerate(("q0", "q_stop")):
        cells = b["labelled_brakes"][i]
        require(
            len(cells) == 3
            and all(
                len(z) == 3 and all(type(x) is int for x in z) and z[2] >= 0 for z in cells
            ),
            "Invalid brake disks",
        )
        q = [Disk(*z) for z in cells]
        centre = q[0] + q[1] + q[2]
        require(centre.x**2 + centre.y**2 <= centre.r**2, "Centre of mass excluded")
        require(sides(q) == b["normalized_sides"][i], "Brake sides mismatch")
        offset = distance(q, record[name])
        require(
            offset == b["brake_distance_upper"][i] and offset * 10**7 < S,
            "Brake distance mismatch",
        )
        edges = [q[j] - q[j - 1] for j in range(3)]
        require(
            min(z.upper() for z in edges) >= b["clearance_lower"], "Brake clearance mismatch"
        )
        potential_lo = sum(Fraction(S * S, z.upper()) for z in edges)
        potential_hi = sum(Fraction(S * S, z.norm() - z.r) for z in edges)
        require(potential_lo <= energy <= potential_hi, "Brake energy mismatch")
        brakes.append(q)
    require(
        all(
            len(b[k]) == 2
            for k in ("labelled_brakes", "normalized_sides", "brake_distance_upper")
        ),
        "Expected two brakes",
    )
    return brakes, tuple(x * (H // S) for x in ts)


def _make_row(index, label, line, record, w, witness_hash):
    brakes, ts = _check_arithmetic(record, w)
    phases = [normalize(q, ts, phase) for q, phase in zip(brakes, ("0", "1/2"), strict=True)]
    different = shape_gap(*phases) > 0
    try:
        image = reversal(w["centre"], w["posterior_radius"], w["box_radius"])
    except ValueError:
        image = None
    require(not different or image is None, "Reversal contradicts the brake enclosures")
    symmetry = "different_shapes" if different else "unresolved"
    if image is not None:
        symmetry = "equal_by_reversal"
    return dict(
        row=index,
        id=label,
        input_row=line,
        m=record["m"],
        input_sha256=w["input_sha256"],
        certificate_sha256=witness_hash,
        packet_sha256=w["packet_sha256"],
        method=w["method"],
        symmetry=symmetry,
        distinct_starts=1 if image is not None else 2 if different else None,
        reversal_image_radius_num=str(image * (H // S)) if image is not None else None,
        phases=phases,
    )


def _table(args):
    proofs = [_read_witness(path) for path in args.certificates]
    require(
        len({digest(encode(w)) for w, _ in proofs}) == len(proofs),
        "The same certificate was supplied twice",
    )
    keys = {w["input_sha256"] for w, _ in proofs}
    require(len(keys) == len(proofs), "Choose one certificate per candidate input")
    fingerprint, inputs = _inputs(args.candidates, keys)
    orbits, labels = [], set()
    for i, (w, witness_hash) in enumerate(proofs, 1):
        line, record = inputs[w["input_sha256"]]
        require(isinstance(record, dict), "Expected one candidate object per selected row")
        label = record.get("id")
        # Identifiers are descriptive only. Keep exported cells unique and avoid
        # interpreting user-supplied strings as formulas in spreadsheet software.
        if not (
            isinstance(label, str)
            and re.fullmatch("[a-zA-Z0-9_][a-zA-Z0-9_.-]{0,127}", label)
            and label not in labels
        ):
            label = f"local-{i}"
            while label in labels:
                label += "_"
        labels.add(label)
        row = _make_row(i, label, line, record, w, witness_hash)
        if args.integrate:
            certify(record, w["input_sha256"], w["method"], args.workers, w)
        orbits.append(row)
    return dict(
        format="trisolaris.starts.v1",
        mode="fresh_integration" if args.integrate else "assuming_stored_enclosures",
        denominator=str(H),
        input_file_sha256=fingerprint,
        orbits=orbits,
    )


def _comparisons(table, args):
    orbits = table["orbits"]
    result = dict(
        mode=table["mode"],
        denominator=str(H),
        pairs=[compare(a, b) for a, b in combinations(orbits, 2)],
        printed=[],
    )
    if args.compare:
        check_catalogue()
        archive = load(DATA / "intervals.json")["orbits"]
        result["catalogue"] = dict(
            mode="assuming_archived_enclosures",
            catalogue_sha256=CATALOGUE_SHA256,
            pairs=[compare(a, b) for a in orbits for b in archive],
        )
    for number, path in enumerate(args.against, 1):
        raw = path.read_bytes()
        rows = printed_rows(io.StringIO(raw.decode("utf-8-sig")), path.suffix.lower() == ".csv")
        result["printed"].append(
            dict(
                mode="printed_coordinates_only",
                reference=number,
                sha256=digest(raw),
                rows=len(rows),
                results=[
                    printed_comparison(orbit, phase, rows)
                    for orbit in orbits
                    for phase in orbit["phases"]
                ],
            )
        )
    return result


def _write(folder, table, comparisons):
    orbits = table["orbits"]
    rows = [(o, p) for o in orbits for p in o["phases"]]
    representatives = [(o, p) for o, p in rows if p["phase"] == "0"]
    starts = [
        (o, p) for o, p in rows if p["phase"] == "0" or o["symmetry"] != "equal_by_reversal"
    ]
    pairs = comparisons["pairs"]
    summary = dict(
        mode=table["mode"],
        certificates=len(orbits),
        phases=len(rows),
        starts=len(starts),
        distinct_pairs=sum(p["result"] == "distinct" for p in pairs),
        unresolved_pairs=sum(p["result"] == "unresolved" for p in pairs),
        unresolved_symmetries=sum(o["symmetry"] == "unresolved" for o in orbits),
        printed_tables=len(comparisons["printed"]),
    )
    if "catalogue" in comparisons:
        archive = comparisons["catalogue"]["pairs"]
        summary["catalogue_pairs"] = len(archive)
        summary["catalogue_unresolved"] = sum(p["result"] == "unresolved" for p in archive)

    files = {
        "intervals.json": encode(table) + b"\n",
        "comparisons.json": encode(comparisons) + b"\n",
    }
    for name, subset in (("orbits", representatives), ("phases", rows), ("starts", starts)):
        f = io.StringIO(newline="")
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerows(csv_row(o, p) for o, p in subset)
        files[name + ".csv"] = f.getvalue().encode()
    files["manifest.json"] = (
        encode(
            dict(summary=summary, sha256={name: digest(data) for name, data in files.items()})
        )
        + b"\n"
    )
    folder.mkdir()
    for name, data in files.items():
        with (folder / name).open("xb") as output:
            output.write(data)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    parser.add_argument(
        "candidates", type=Path, help="Source candidate JSONL or one .json object"
    )
    parser.add_argument(
        "certificates", type=Path, nargs="+", help="Local v1 certificates in export order"
    )
    parser.add_argument("-o", "--output", type=Path, required=True, help="New directory")
    parser.add_argument(
        "--integrate", action="store_true", help="Replay each local certificate before export"
    )
    parser.add_argument("--workers", type=int, default=2, help="Replay threads (1-32)")
    parser.add_argument(
        "--compare",
        action="store_true",
        help="Check separation from the 100 archived enclosures",
    )
    parser.add_argument(
        "--against",
        type=Path,
        action="append",
        default=[],
        help="Printed starts CSV or Sofia free-fall table. Repeatable.",
    )
    args = parser.parse_args()
    require(1 <= args.workers <= 32, "Use 1 to 32 workers")
    require(not args.output.exists(), "Output directory already exists")
    table = _table(args)
    result = _comparisons(table, args)
    print(encode(_write(args.output, table, result)).decode())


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
        csv.Error,
        EOFError,
    ) as exc:
        raise SystemExit(f"Export failed: {exc}") from exc
