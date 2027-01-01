"""Verify file identities and the link between the two recorded shooting proofs."""

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BASE = ROOT / "verification" / "h1"
GMP = BASE / "reference"
ARB = BASE / "witness"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def bind():
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        sha, name = line.split("  ", 1)
        path = (ROOT / name).resolve()
        check(
            path.is_relative_to(ROOT) and digest(path) == sha,
            f"manifest mismatch {name}",
        )
    inputs = json.loads((BASE / "inputs.json").read_bytes())
    proof = json.loads((GMP / "report.json").read_bytes())
    rows = json.loads((ARB / "results.json").read_bytes())
    code = (GMP / "verify.cpp").read_text()
    scale = 2**240
    check(
        proof["denominator"] == scale and digest(GMP / "verify.cpp") == proof["sha256"],
        "GMP source or denominator",
    )
    check([r["case"] for r in rows] == ["eight", "fourteen"], "cases")
    for row, prefix, power, raw, k in zip(
        rows,
        ("eight", "other"),
        (11, 20),
        ("213213", "21231232321321"),
        (31, 501),
        strict=True,
    ):
        name = row["case"]
        values = inputs["cases"][name]
        check(
            values == row["inputs"] + [row["radius_bits"]],
            "different shooting parameters",
        )
        check(row["source_sha256"] == inputs["source_sha256"], "input provenance")
        check(
            row["worker_output_sha256"] == digest(ARB / "records" / (name + ".txt")),
            "arc",
        )
        for j, value in enumerate(values[1:4], 1):
            check(code.count(f'var("{value}",{j})') == 1, "free parameters differ")
        if name == "eight":
            check(
                values[0] == "-1" and "Row y={-one,D(),D(),D(),one,D()" in code,
                "Euler launch",
            )
        else:
            check(f'D a(I(string("{values[0]}")))' in code, "fixed coordinate")
        radius = scale // 10**power
        check(scale < (1 << values[4]) * radius, "shooting cubes not strictly nested")
        center = proof["tests"][prefix + "-center"]
        cube = proof["tests"][prefix + "-box"]
        for record, dim in ((center, 1), (cube, 4)):
            word = "2" if name == "eight" else "2123"
            check(record["status"] == f"PASS {dim} {word} {k}", "GMP branch")
            check(
                len(record["units"]) == 3
                and all(type(x) is int and x >= 0 for x in record["units"]),
                "GMP rows",
            )
        check(
            4 * max(center["units"]) < radius and 2 * max(cube["units"]) < scale,
            "GMP fixed-point bound",
        )
        z = row["scale"]
        check(
            row["contraction_upper"] + (1 << values[4]) * row["shot_offset_upper"] < z,
            "Arb fixed-point bound",
        )
        lo, hi = row["kappa"]
        check(
            0 < lo <= hi and hi * 1000 < k * z and (name == "eight" or 2 * lo > z),
            "thickness",
        )
        check(
            row["separation_lower"] > 0
            and row["word"] == row["cyclically_reduced"] == raw,
            "separation or word",
        )
        check(
            all(raw != raw[j:] + raw[:j] for j in range(2, len(raw), 2)),
            "signed period",
        )
    print(
        "Both input triples, nested cubes, contraction bounds and signed words agree."
    )


def run(*command):
    subprocess.run(command, cwd=ROOT, check=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--full", action="store_true", help="rebuild and validate both flows"
    )
    args = cli.parse_args()
    bind()
    py = [sys.executable, "-B"]
    run(*py, ARB / "verify.py")
    run(*py, ARB / "tests.py")
    if args.full:
        run(*py, GMP / "replay.py")
        run("bash", ARB / "build.sh")
        run(*py, ARB / "verify.py", "--integrate")
        run(*py, ARB / "controls.py")
        print("Fresh GMP and Arb integrations and controls passed.")
    else:
        print("Stored records only. Use --full for fresh integrations.")
