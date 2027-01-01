"""Test local shooting-root identity after a positive Kepler rescaling."""

import argparse
import json
import os
from dataclasses import dataclass
from fractions import Fraction
from itertools import permutations
from math import isqrt
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = "1"

from catalogue import CATALOGUE_SHA256, DATA, H, check_catalogue, load
from certify import CREDIT, certify
from export import _inputs, _make_row, _read_witness
from flows import enclose
from freefall import compare, shape_gap
from geometry import S, require
from replay import verify


@dataclass(frozen=True)
class Enclosure:
    """All shooting coordinates and radii use denominator H. Energy uses S."""

    energy: int
    posterior: list
    error: int
    centre: list
    radius: int
    orbit: dict
    provenance: dict
    word: str


def _lift(nodes):
    return [[x * (H // S) for x in row] for row in nodes]


def local(path, candidates, index, workers, integrate):
    witness, sha = _read_witness(path)
    key = witness["input_sha256"]
    source, selected = _inputs(candidates, {key})
    line, record = selected[key]
    require(isinstance(record, dict), "Expected a shooting record")
    orbit = _make_row(index, f"local-{index}", line, record, witness, sha)
    if integrate:
        certify(record, key, witness["method"], workers, witness)
    centre = _lift(witness["centre"]["X"])
    meta = dict(
        type="local",
        input_sha256=key,
        input_file_sha256=source,
        input_row=line,
        certificate_sha256=sha,
        packet_sha256=witness["packet_sha256"],
        method=witness["method"],
    )
    return Enclosure(
        witness["centre"]["E"],
        centre,
        witness["posterior_radius"] * (H // S),
        centre,
        witness["box_radius"] * (H // S),
        orbit,
        meta,
        witness["syzygy"],
    )


def archived(index, workers, integrate):
    require(1 <= index <= 100, "Catalogue row must be between 1 and 100")
    check_catalogue()
    orbit = load(DATA / "intervals.json")["orbits"][index - 1]
    solution = load(DATA / "solutions" / (orbit["id"] + ".json.gz"))
    if integrate:
        verify(orbit, solution, enclose(solution, workers))
    sharp = solution["levels"][-1]
    require(1 << sharp["bits"] == H, "Unexpected final catalogue grid")
    meta = dict(
        type="catalogue",
        row=index,
        id=orbit["id"],
        catalogue_sha256=CATALOGUE_SHA256,
        packet_sha256=solution["packet_sha256"],
    )
    return Enclosure(
        solution["base"]["E"],
        sharp["adjusted"],
        int(sharp["error"]),
        _lift(solution["base"]["X"]),
        solution["radius"] * (H // S),
        orbit,
        meta,
        solution["word"],
    )


def scaled_bounds(x, squared_factor):
    """Tight integer hull of x * sqrt(squared_factor), including signed velocities."""
    require(squared_factor > 0, "The length scale must be positive")
    n = x * x * squared_factor.numerator
    d = squared_factor.denominator
    lo = isqrt(n // d)
    hi = lo + int(lo * lo * d < n)
    return (-hi, -lo) if x < 0 else (lo, hi)


def inclusion(source, target):
    """Enclose every transformed posterior coordinate inside one uniqueness box."""
    require(source.energy < 0 and target.energy < 0, "Expected negative energies")
    require(source.error >= 0 and target.radius > 0, "Invalid shooting radii")
    require(len(source.posterior) == len(target.centre) > 0, "Different shooting dimensions")
    scale = Fraction(source.energy, target.energy)
    factors = (scale**2, 1 / scale, scale**3)
    worst = -1
    for i, (row, box) in enumerate(zip(source.posterior, target.centre, strict=True)):
        require(len(row) == len(box) == 6, "Expected six coordinates per node")
        for j, (x, c) in enumerate(zip(row, box, strict=True)):
            factor = factors[j // 2]
            low = scaled_bounds(x - source.error, factor)[0]
            high = scaled_bounds(x + source.error, factor)[1]
            deviation = max(c - low, high - c)
            if deviation > worst:
                worst = deviation
                node = i + 1
                field = ("a", "b", "u", "v", "t0", "t1")[j]
    return dict(
        length_scale_num=str(scale.numerator),
        length_scale_den=str(scale.denominator),
        strict=worst < target.radius,
        maximum_deviation_upper_num=str(worst),
        target_radius_num=str(target.radius),
        margin_lower_num=str(target.radius - worst),
        limiting_node=node,
        limiting_field=field,
    )


def _words_compatible(first, second):
    # Local witnesses keep the entire labelled sequence. The original 100
    # store a half-word canonicalized over label permutations and reversal.
    if second.provenance["type"] == "local":
        return first.word == second.word
    half = first.word[: len(first.word) // 2]
    return second.word == min(
        w.translate(str.maketrans("123", "".join(p)))
        for p in permutations("123")
        for w in (half, half[::-1])
    )


def decide(first, second):
    separation = compare(first.orbit, second.orbit)
    edges = {}
    if len(first.centre) == len(second.centre):
        edges["first_to_second"] = inclusion(first, second)
        edges["second_to_first"] = inclusion(second, first)
    if any(edge["strict"] for edge in edges.values()):
        # Equal labelled roots must also agree on ordered brakes and crossings.
        require(
            separation["result"] != "distinct"
            and all(
                not shape_gap(a, b)
                for a, b in zip(first.orbit["phases"], second.orbit["phases"], strict=True)
            )
            and _words_compatible(first, second),
            "Containment contradicts the reported observables",
        )
        outcome = "same"
        reason = "posterior_inside_uniqueness_box"
    elif separation["result"] == "distinct":
        outcome = "distinct"
        reason = "separated_invariant_period_or_brakes"
    else:
        outcome = "unresolved"
        reason = "no_strict_containment" if edges else "different_node_counts"
    return dict(
        result=outcome,
        reason=reason,
        denominator=str(H),
        inclusions=edges,
        T_star_gap_lower_num=separation["T_star_gap_lower_num"],
        shape_gap_lower_num=separation["shape_gap_lower_num"],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    parser.add_argument("candidates", type=Path, help="First JSON or JSONL candidate file")
    parser.add_argument("first", type=Path, help="First local certificate")
    parser.add_argument("second", type=Path, nargs="?", help="Second local certificate")
    parser.add_argument(
        "--other-candidates", type=Path, help="Separate input for the second certificate"
    )
    parser.add_argument(
        "--catalogue-row", type=int, help="Use this archived row as the second witness"
    )
    parser.add_argument(
        "--integrate", action="store_true", help="Rebuild both sets of flow enclosures"
    )
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    require(1 <= args.workers <= 32, "Use 1 to 32 workers")
    require(
        (args.catalogue_row is None) != (args.second is None),
        "Supply either a second certificate or --catalogue-row",
    )
    require(
        args.second is not None or args.other_candidates is None,
        "Unexpected second candidate file",
    )
    first = local(args.first, args.candidates, 1, args.workers, args.integrate)
    if args.second is None:
        second = archived(args.catalogue_row, args.workers, args.integrate)
    else:
        second = local(
            args.second,
            args.other_candidates or args.candidates,
            2,
            args.workers,
            args.integrate,
        )
    report = decide(first, second)
    report.update(
        mode="fresh_integration" if args.integrate else "assuming_stored_enclosures",
        first=first.provenance,
        second=second.provenance,
    )
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    try:
        main()
    except (
        ArithmeticError,
        ValueError,
        OSError,
        KeyError,
        IndexError,
        TypeError,
        RuntimeError,
        EOFError,
    ) as exc:
        raise SystemExit(f"Comparison failed: {exc}") from exc
