"""Compare the Euler proof with a one-node fixed-energy shooting certificate.

Run both verifiers again with --integrate. The default check is conditional on
the two stored enclosures. A failed containment test leaves identity open.
"""

import argparse
import hashlib
import json
import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

from prove import CREDIT, PROFILES, matches_receipt, prove, read, require, unique

S = 2**197
DIGITS = {"direct": 24, "segments": 24, "extended": 28, "narrow": 34}


def root_bounds(x):
    require(x > 0, "Positive scaling required")
    unit = 2**512
    k = math.isqrt(x.numerator * unit**2 // x.denominator)
    return Q(k, unit), Q(k + 1, unit)


def identify(euler, other):
    require(
        euler["format"] == "trisolaris.arb-euler.v1"
        and other["format"] == "trisolaris.local.v1",
        "Unknown receipt",
    )
    require(
        euler["status"] == other["status"] == "local_interval_inclusion", "Missing inclusion"
    )
    result = euler["result"]
    data = result["enclosures"]
    q, defect = [Q(data[k][1]) for k in ("contraction", "defect")]
    r = Q(result["radius"])
    require(0 <= q < 1 and 0 <= defect < (1 - q) * r, "Invalid Euler contraction")
    rho = defect / (1 - q)

    def pair(k):
        a, b = map(Q, data[k])
        require(a == b and a > rho, "Invalid Euler centre")
        return a - rho, a + rho

    x, y, t = map(pair, ("vx", "vy", "quarter"))
    reference = other["centre"]
    energy = -Q(reference["E"], S)
    require(
        energy > 0 and len(reference["X"]) == 1 and len(reference["X"][0]) == 6,
        "Need a one-node fixed-energy certificate",
    )
    size = other["box_radius"]
    require(
        type(size) is int
        and size == S // (10 ** DIGITS[other["method"]])
        and 0 <= other["posterior_radius"] < size,
        "Invalid shooting contraction",
    )
    a = (Q(5, 2) - 3 * (x[1] ** 2 + y[1] ** 2)) / energy
    b = (Q(5, 2) - 3 * (x[0] ** 2 + y[0] ** 2)) / energy
    left, right = root_bounds(a)[0], root_bounds(b)[1]
    time = (t[0] * a * left, t[1] * b * right)
    intervals = [
        (-b, -a),
        (a, b),
        (x[0] / right, x[1] / left),
        (y[0] / right, y[1] / left),
        time,
        time,
    ]
    maximum = max(
        abs(value - Q(centre, S))
        for (lo, hi), centre in zip(intervals, reference["X"][0], strict=True)
        for value in (lo, hi)
    )
    require(maximum < Q(size, S), "Containment unresolved")
    return dict(
        result="same_normalized_orbit",
        maximum_deviation=str(maximum),
        outer_radius=str(Q(size, S)),
        margin=str(Q(size, S) - maximum),
        credit=CREDIT,
    )


def compare(source, row, receipt, candidate, certificate, integrate):
    a = json.loads(receipt.read_bytes(), object_pairs_hook=unique)
    b = json.loads(certificate.read_bytes(), object_pairs_hook=unique)
    values, h = read(source, row)
    require(
        a["input_sha256"] == h and list(a["inputs"][k] for k in ("vx", "vy", "T")) == values,
        "Euler input changed",
    )
    require(
        b["input_sha256"] == hashlib.sha256(candidate.read_bytes().strip()).hexdigest(),
        "Shooting input changed",
    )
    require(a["parameters"] == list(PROFILES[a["method"]]), "Unknown profile")
    if integrate:
        current = prove(source, row, a["method"])
        require(matches_receipt(current, a), "Euler replay differs")
        run = subprocess.run(
            [
                sys.executable,
                Path(__file__).resolve().parents[1] / "certify.py",
                candidate,
                "--replay",
                certificate,
                "--workers",
                "1",
            ],
            capture_output=True,
            text=True,
        )
        require(run.returncode == 0, "Shooting replay failed")
    return dict(
        mode="fresh_integration" if integrate else "assuming_stored_enclosures",
        euler_sha256=hashlib.sha256(receipt.read_bytes()).hexdigest(),
        shooting_sha256=hashlib.sha256(certificate.read_bytes()).hexdigest(),
        **identify(a, b),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "euler_receipt", "candidate", "shooting_certificate"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--row", type=int, default=1)
    parser.add_argument("--integrate", action="store_true")
    opt = parser.parse_args()
    try:
        print(
            json.dumps(
                compare(
                    opt.source,
                    opt.row,
                    opt.euler_receipt,
                    opt.candidate,
                    opt.shooting_certificate,
                    opt.integrate,
                ),
                indent=2,
            )
        )
    except (KeyError, TypeError, OSError, ValueError, ArithmeticError) as exc:
        raise SystemExit(str(exc))
