"""Emit finite order nonresonance proofs from a mass receipt or two rational intervals."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from fractions import Fraction
from math import ceil, floor
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), "Duplicate JSON key")
    return result


def indices(raw):
    obj = json.loads(raw, object_pairs_hook=unique)
    if isinstance(obj, dict):
        if "arithmetic" in obj:
            obj = obj["arithmetic"]["spectrum"]
        obj = obj["reciprocal_indices"]
    require(isinstance(obj, list) and len(obj) == 2, "Expected two interval pairs")
    boxes = []
    for bounds in obj:
        require(isinstance(bounds, list) and len(bounds) == 2, "Invalid interval")
        require(
            all(
                type(x) in (str, int)
                and len(str(x)) <= 2048
                and re.fullmatch(r"-?[0-9]+(?:/[0-9]+)?", str(x))
                for x in bounds
            ),
            "Use rational strings or integer endpoints",
        )
        lo, hi = map(Fraction, bounds)
        require(-2 < lo <= hi < 2, "An index is not strictly inside (-2,2)")
        boxes.append((lo, hi))
    return boxes


def track(box, scale, order):
    lo, hi = box
    z = round(scale * (lo + hi) / 2)
    r = max(z - floor(lo * scale), ceil(hi * scale) - z)
    values = [(2 * scale, 0), (z, r)]
    for _ in range(order - 1):
        a, p = values[-2]
        b, q = values[-1]
        mid = round(Fraction(z * b, scale)) - a
        total = 2 * scale * r + abs(z) * q + scale * p + abs(z * b - scale * (a + mid))
        values.append((mid, (total + scale - 1) // scale))
    return values


def gaps(first, second, order):
    for i, (x, r) in enumerate(first):
        for j, (y, s) in enumerate(second):
            if 0 < i + j <= order:
                yield abs(x - y) - r - s, i, j


def emit(raw, order=24, digits=27, probe=None):
    require(type(order) is int and 1 <= order <= 64, "Order must be an integer from 1 to 64")
    require(type(digits) is int and 1 <= digits <= 100, "Scale exponent out of range")
    boxes = indices(raw)
    scale = 10**digits
    a, b = [track(box, scale, order) for box in boxes]
    sep, i, j = min(gaps(a, b, order))
    require(sep > 0, f"Inconclusive cosine separation at orders {i} and {j}")
    fingerprint = hashlib.sha256(raw).hexdigest()
    ns = "Orbit" + fingerprint[:16] + "N" + str(order) + "D" + str(digits)

    extra = ""
    if probe is not None:
        i, j = probe
        require(
            type(i) is int and type(j) is int and min(i, j) >= 0 and 0 < i + j <= order,
            "Invalid probe orders",
        )
        ns += f"P{i}Q{j}"
        local = abs(a[i][0] - b[j][0]) - a[i][1] - b[j][1]
        extra = f"""
theorem probe (x y : ℝ) (hx : first.contains (2 * Real.cos x))
    (hy : second.contains (2 * Real.cos y)) (k l m : ℤ)
    (hk : k.natAbs = {i}) (hl : l.natAbs = {j}) :
    (({local} : ℤ) : ℝ) / (2 * (({scale} : ℤ) : ℝ)) ≤
    |(k : ℝ) * x + l*y - m*(2*Real.pi)| := by
  have h : apart {local} (point xs {i}) (point ys {j}) = true := by decide +kernel
  apply single (D := {scale}) (by decide) h
  · rw [hk]
    exact track_sound (by decide) horizontal hx _ (by decide)
  · rw [hl]
    exact track_sound (by decide) vertical hy _ (by decide)

#print axioms probe
"""

    def segment(pair):
        lo, hi = pair
        return f"⟨{lo.numerator}, {lo.denominator},\n  {hi.numerator}, {hi.denominator}⟩"

    def table(items):
        return "[\n    " + ",\n    ".join(f"⟨{m}, {r}⟩" for m, r in items) + "]"

    return f"""import Resonance

-- Generated with resonance.py. Input SHA-256 {fingerprint}.
-- The bounds on the two reciprocal indices remain hypotheses.
namespace {ns}
open Resonance
set_option autoImplicit false
set_option maxHeartbeats 3000000
set_option maxRecDepth 8000

def first : Segment := {segment(boxes[0])}
def second : Segment := {segment(boxes[1])}

def xs : Track := {table(a)}
def ys : Track := {table(b)}

theorem horizontal : trackCheck first {scale} {order} xs = true := by decide +kernel
theorem vertical : trackCheck second {scale} {order} ys = true := by decide +kernel
theorem gaps : separated {sep} {order} xs ys = true := by decide +kernel

theorem bound (x y : ℝ) (hx : first.contains (2 * Real.cos x))
    (hy : second.contains (2 * Real.cos y)) :
    Margin {order} x y ((({sep} : ℤ) : ℝ) / (2 * (({scale} : ℤ) : ℝ))) :=
  certify (D := {scale}) (by decide) horizontal vertical gaps hx hy

theorem result (x y : ℝ) (hx : first.contains (2 * Real.cos x))
    (hy : second.contains (2 * Real.cos y)) : Nonresonant {order} x y :=
  exclude (by norm_num) (bound x y hx hy)

#print axioms bound
#print axioms result
{extra}
end {ns}
"""


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument(
        "--probe",
        nargs=2,
        type=int,
        metavar=("I", "J"),
        help="Also give a separate bound for this absolute coefficient pair",
    )
    p.add_argument("--order", type=int, default=24)
    p.add_argument("--digits", type=int, default=27)
    p.add_argument("-o", "--output", type=Path, required=True)
    args = p.parse_args()
    data = emit(args.input.read_bytes(), args.order, args.digits, args.probe)
    with args.output.open("x", encoding="utf-8") as f:
        f.write(data)


if __name__ == "__main__":
    try:
        main()
    except (KeyError, ValueError, ArithmeticError, OSError, TypeError) as error:
        raise SystemExit(str(error))
