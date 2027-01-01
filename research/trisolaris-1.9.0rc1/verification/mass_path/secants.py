"""Single-shooting checks for two displaced mass ratios."""

import json
from fractions import Fraction as Q
from pathlib import Path

from certify import BASE, HERE, I, audit, exact_decimal, read, require
from prove import inspect
from prove import prove as single


def source(label):
    return BASE / "examples/inputs" / (label + ".json"), BASE / "examples/proofs" / (
        label + ".json"
    )


def test_shift(axis, directory, fresh):
    release, old = source("s01")
    original = read(old)
    case = read(HERE / "examples/s01.json")
    patch = audit(release, old, case)["result"]
    delta = Q(1, 1 << 56)
    require(delta < Q(patch["mass_halfwidth"]), "Test point outside the mass patch")
    js = read(release)
    js["masses"] = ["1", "1", "1"]
    js["masses"][axis + 1] = exact_decimal(1 + delta)
    key = ("b", "c")[axis]
    dest = directory / (key + ".json")
    proof = directory / (key + ".receipt.json")
    req = json.dumps(js, indent=2) + "\n"
    if fresh:
        with dest.open("x") as f:
            f.write(req)
        receipt = single(dest, "short", 54, 0, 2)
        with proof.open("x") as f:
            print(json.dumps(receipt, indent=2), file=f)
    require(dest.read_text() == req, "Source changed")
    receipt = inspect(dest, read(proof))
    slopes = [I(*a[axis]) for a in patch["shape"]["jacobian"]] + [
        I(*patch["period_gradient"][axis]) / 2
    ]
    answer = []
    for name, slope in zip(("x", "y", "half"), slopes, strict=True):
        left = I(*original["arithmetic"]["root_box"][name])
        right = I(*receipt["arithmetic"]["root_box"][name])
        predicted = left + delta * slope
        require(
            right.lo < predicted.lo <= predicted.hi < right.hi, "Cannot identify displaced root"
        )
        mid = (right.lo + right.hi) / 2
        eps = Q(receipt["arithmetic"]["posterior_radius"])
        secant = (I(mid - eps, mid + eps) - left) / delta
        require(secant.overlaps(slope), "Inconsistent derivative")
        answer.append(secant)
    print(
        key,
        "secant midpoints for x, y, half-period",
        *(float((a.lo + a.hi) / 2) for a in answer),
    )


def main():
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", nargs="?", type=Path)
    opts = p.parse_args()
    if opts.output:
        opts.output.mkdir()
    for axis in (0, 1):
        test_shift(axis, opts.output or HERE / "checks", bool(opts.output))


if __name__ == "__main__":
    main()
