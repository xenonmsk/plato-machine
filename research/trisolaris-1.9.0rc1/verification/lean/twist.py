"""Recompute the four integer boxes used by S2Twist.lean."""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "normal_form"))
from certify import ROOT, assess, configure, load, require, unique  # noqa: E402


def check():
    configure()
    p = load(ROOT)
    flights = json.loads(
        ROOT.parents[1].joinpath("flights.json").read_bytes(), object_pairs_hook=unique
    )
    results = assess(p, flights)
    require(results["nonsingular"] and results["wider"]["scale"] == 1, "missing twist")
    a, b, c, d = [x for row in results["wider"]["twist"] for x in row]
    source = (HERE / "S2Twist.lean").read_text()
    ranges = " ∧\n".join(
        f"  ({low} ≤ {v} ∧ {v} ≤ {high})"
        for v, (low, high) in zip("abcd", (a, b, c, d), strict=True)
    )
    section = source.split("def Encloses (a b c d : ℝ) : Prop :=\n", 1)[1].split("\n\n", 1)[0]
    require(section == ranges, "different Lean hypotheses")
    print("S2 twist hypotheses match the stored cubic flights.")


if __name__ == "__main__":
    check()
