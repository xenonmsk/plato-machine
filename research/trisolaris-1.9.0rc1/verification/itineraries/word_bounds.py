"""Exact arithmetic shared by the finite-prefix and periodic-word checks."""

from __future__ import annotations

import json
import re
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "syzygies"))
import cells  # noqa: E402

CREDIT = cells.CREDIT
require = cells.require


def read(path):
    return json.loads(path.read_bytes(), object_pairs_hook=cells.unique)


def save(path, record):
    with path.open("x") as f:
        print(json.dumps(record, allow_nan=False, separators=(",", ":")), file=f)


def digits(word, limit):
    require(
        type(word) is str and re.fullmatch("[123]+", word) and len(word) <= limit,
        "Expected a nonempty string of labels 1, 2, 3",
    )
    return word


def decimal(x, places=58):
    """Floor to the given decimal grid. Every coverage claim is checked afterwards."""
    return f"{x.numerator * 10**places // x.denominator}e-{places}"


def domain(spec):
    """Closed release square and Cartesian product of three mass intervals."""
    cells.arguments(spec)

    def bounds(center, bits):
        d = Q(1, 1 << bits) if bits else Q(0)
        a = cells.rational(center)
        return a - d, a + d

    return (
        {k: bounds(spec[k], spec["bits"]) for k in ("x", "y")},
        [bounds(m, spec["mass_bits"]) for m in spec["masses"]],
    )


def compare(old, fresh):
    """Require consistent native outputs when reintegrating with another build."""
    require(old["input"] == fresh["input"], "Different input")
    require(cells.inspect(old) == cells.inspect(fresh), "Different word")
    for a, b in zip(old["events"], fresh["events"], strict=True):
        for key in ("time", "x", "y", "I"):
            l0, r0 = cells.interval(a[key])
            l1, r1 = cells.interval(b[key])
            require(max(l0, l1) <= min(r0, r1), "Disjoint crossing bounds")
