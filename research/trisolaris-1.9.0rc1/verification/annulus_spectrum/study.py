"""Audit the 3D Floquet comparison or replay the attached short flights."""

import argparse
import csv
import io
import json
from pathlib import Path

from transport import HERE, PAIRS, holdout, integrate, roots, solve

# Importing transport exposes the sibling Jacobi proof modules.
# isort: split
from audit import compare, inspect, require, witness
from isolation import certificate
from launch import initial
from rational_replay import check as check_indices
from reduce import B, physical
from resonances import SCALE, decimal_box, scan
from slab import link

SAMPLE = HERE / "sample"


def edges(box):
    def render(n):
        a, b = divmod(abs(n), SCALE)
        return ("-" if n < 0 else "") + f"{a}.{b:026d}"

    return list(map(render, decimal_box(box)))


def test_pair(p, n, pos, neg):
    r = B(n) / p
    d = (2 * r * r / 3).root(3)
    a, b, c = pos
    u, v, w = neg
    require(a + b - c > 0 and u - v - w < 0, "opposite gap prediction failed")
    values = [
        (a + u) / (2 * n * r),
        (a - u) / (2 * n * r**2),
        (b + v) / (2 * n * d**2),
        (a + b - c - u + v + w) / (2 * n * r**2),
    ]
    targets = [B(1) / 4, B(25) / 32, B(3) / 16, B(13) / 16]
    units = [10, 10, 3, 200]
    for x, goal, tol in zip(values, targets, units, strict=True):
        require(abs(x - goal) * 1000000 < tol, "frequency prediction unresolved")
    return dict(
        p=p,
        n=n,
        estimates=list(map(edges, values)),
        positive_gap=edges(a + b - c),
        negative_gap=edges(u - v - w),
    )


def same(old, new):
    for u, v in zip(old[:3], new[:3], strict=True):
        require(all(x.overlaps(y) for x, y in zip(u, v, strict=True)), "incompatible spectra")
    require(old[3] == new[3], "opposite Krein signatures")


def row_table(p, n, z, res):
    q, h, w, s = z
    row = dict(p=p, n=n, power=2 * (p - n))
    for name, field in (("relative_index", q), ("full_index", h), ("frequency", w)):
        for mode, value in zip("ABC", field, strict=True):
            row[f"{name}_{mode}_lo"], row[f"{name}_{mode}_hi"] = edges(value)
    for mode, k in zip("ABC", s, strict=True):
        row[f"krein_{mode}"] = k
    row["gap64_lower"] = res["gap_lower"]
    row["gap64_scale"] = res["scale"]
    row["gap64_triple"] = " ".join(map(str, res["limiting_triple"]))
    return row


def assess(flights, tangents):
    original = roots()
    for key, flight in zip(holdout(), flights, strict=True):
        require(flight == witness("held-out", key, flight["raw"]), "incorrect target")
        link(*key[:2], inspect(flight["raw"], key))
    summary = {}
    rows = []
    for root, tangent in zip(original + flights, tangents, strict=True):
        p, n, *_ = root["inputs"]
        z = physical(root, tangent)
        check_indices(root, tangent, z)
        if root["group"] == "repeat":
            same(summary[p, n], z)
            continue
        require((p, n) not in summary, "duplicate orbit")
        summary[p, n] = z
        res = scan(z[2])
        require(res["gap_lower"] > 0, "possible low-order resonance")
        rows.append(row_table(p, n, z, res))
    tests = [test_pair(p, n, summary[p, n][2], summary[p, -n][2]) for p, n in PAIRS]
    require(len(rows) == 38 and len(tangents) == 46, "incorrect sample count")
    text = io.StringIO()
    writer = csv.DictWriter(text, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return text.getvalue(), tests


def write(path, flights, tangents):
    csv_text, tests = assess(flights, tangents)
    path.mkdir()
    for k, data in (
        ("new-quarters", flights),
        ("initial-states", list(map(initial, flights))),
        ("tangent", tangents),
        ("comparison", tests),
        ("isolation", certificate(csv.DictReader(io.StringIO(csv_text)))),
    ):
        (path / f"{k}.json").write_text(json.dumps(data, indent=2) + "\n")
    (path / "spectrum.csv").write_text(csv_text)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--integrate",
        action="store_true",
        help="recompute the 46 tangent flights and eight new roots",
    )
    cli.add_argument("-o", type=Path, help="new folder for a fresh replay")
    arg = cli.parse_args()
    require(not arg.o or arg.integrate, "fresh results only")

    def read(name):
        return json.loads((SAMPLE / f"{name}.json").read_bytes())

    flights, tangents = read("new-quarters"), read("tangent")
    text, tests = assess(flights, tangents)
    require(
        text == (SAMPLE / "spectrum.csv").read_text() and tests == read("comparison"),
        "unexpected tables",
    )
    require(
        list(map(initial, flights)) == read("initial-states"), "inconsistent initial states"
    )
    result = certificate(csv.DictReader(io.StringIO(text)))
    require(result == read("isolation"), "frequency cutoff mismatch")
    print(
        "Root-of-unity exclusions through",
        result["through"],
        "for all modes and",
        result["normal_through"],
        "for the normal pair.",
    )
    print("Stored enclosures assumed. 38 simple reduced spatial spectra, 8 mesh checks.")
    print("Order 64 nonresonance, 4/4 paired frequency predictions passed.")
    if arg.integrate:
        extra = [solve(key) for key in holdout()]
        for old, new in zip(flights, extra, strict=True):
            compare(inspect(old["raw"], old["inputs"]), inspect(new["raw"], new["inputs"]))
        original = roots()
        new_tangents = []
        for previous, new, record in zip(
            original + flights, original + extra, tangents, strict=True
        ):
            tangent = integrate(new)
            same(physical(previous, record), physical(new, tangent))
            new_tangents.append(tangent)
        if arg.o:
            write(arg.o, extra, new_tangents)
        else:
            assess(extra, new_tangents)
        print(
            "Fresh tangent replay and eight new roots agree. The original orbit enclosures remain inputs."
        )


if __name__ == "__main__":
    main()
