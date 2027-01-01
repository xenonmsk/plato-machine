"""Review the example receipts or re-integrate and identify their roots.

Without --integrate this uses only the saved flow enclosures. The optional
integration uses the locally compiled verifier and can run for many minutes.
"""

from __future__ import annotations

import argparse
import json
import re
from fractions import Fraction as Q
from pathlib import Path

from prove import CREDIT, HERE, inspect, parse, prove, unique
from rational import require

EXAMPLES = HERE / "examples"


def rounded(x, digits=7, up=False):
    scale = 10**digits
    n = Q(x) * scale
    integer = -((-n) // 1) if up else n // 1
    a, b = divmod(abs(integer), scale)
    return f"{'-' if integer < 0 else ''}{a}.{b:0{digits}d}"


def enclosure(z):
    return f"[{rounded(z[0])}, {rounded(z[1], up=True)}]"


def same_branch(old, fresh):
    """Use the common parameters and local uniqueness, even after rounding changes."""
    require(old["input_sha256"] == fresh["input_sha256"], "Different input")
    a, b = old["arithmetic"], fresh["arithmetic"]
    require(a["mass_box"] == b["mass_box"], "Different mass domains")
    # Each point of the new branch is inside its own posterior error bound.
    # Place that bound wholly inside the original contraction cube.
    rad = Q(b["posterior_radius"])
    for k in ("x", "y", "half"):
        lo, hi = map(Q, a["root_box"][k])
        center = sum(map(Q, b["root_box"][k])) / 2
        require(lo < center - rad and center + rad < hi, f"Identity unresolved for {k}")
    for claim in ("classification", "nonresonant_through"):
        require(a["spectrum"][claim] == b["spectrum"][claim], "Different spectrum verdict")


def review(label, integrate=False, destination=None):
    require(re.fullmatch("[A-Za-z0-9_-]+", label), "Expected example identifier")
    path = EXAMPLES / "inputs" / f"{label}.json"
    saved = EXAMPLES / "proofs" / path.name
    old = inspect(path, json.loads(saved.read_bytes(), object_pairs_hook=unique))
    if integrate:
        p = old["parameters"]
        result = prove(path, old["profile"], p[3], p[6], p[5])
        same_branch(old, result)
        if destination:
            with (destination / path.name).open("x") as out:
                json.dump(result, out, indent=2, allow_nan=False)
                out.write("\n")
    else:
        result = old
    bits = result["parameters"][-1]
    v = result["arithmetic"]
    spec = v["spectrum"]
    _, balls = parse(result["output"])
    return [
        label,
        f"2^-{bits}" if bits else "fixed",
        rounded(v["inclusion_ratio"], up=True),
        rounded(balls["distance"].lo, 10),
        enclosure(v["T_star"]),
        spec["classification"],
        str(spec["nonresonant_through"] or "—"),
        " ".join(map(enclosure, spec["reciprocal_indices"])) or "—",
    ]


def main():
    cli = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    cli.add_argument("labels", nargs="*")
    cli.add_argument("--integrate", action="store_true")
    cli.add_argument("--save", type=Path, help="Write fresh receipts to a new directory")
    args = cli.parse_args()
    if args.save:
        require(args.integrate, "Saving requires --integrate")
        args.save.mkdir(parents=True, exist_ok=False)
    selected = args.labels or sorted(p.stem for p in (EXAMPLES / "proofs").glob("*.json"))
    require(selected and len(set(selected)) == len(selected), "Missing or duplicate case")
    print(
        "New integration and root comparison."
        if args.integrate
        else "Stored algebra only. No new integration."
    )
    print(
        "| Case | Mass radius | Ratio ≤ | Separation ≥ | T* | Reduced spectrum | Nonresonance order | Real indices |"
    )
    print("|---|---|---|---|---|---|---|---|")
    for name in selected:
        print("| " + " | ".join(review(name, args.integrate, args.save)) + " |", flush=True)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, KeyError, IndexError, TypeError, ArithmeticError) as e:
        raise SystemExit(str(e))
