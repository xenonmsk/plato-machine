"""Exclude simultaneous rest before a finite horizon over an entire Euler velocity cell."""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

from prove import CREDIT, HERE, bounds, require

BINARY = HERE / "build" / "cell"


def exclude(vx, vy, radius_bits, period, kernel=BINARY):
    require(type(radius_bits) is int and 3 <= radius_bits <= 120, "Unsupported cell size")
    for item in (vx, vy, period):
        require(isinstance(item, str) and len(item) < 100, "Use finite positive decimal values")
        d = Decimal(item)
        require(d.is_finite() and Decimal("1e-80") < d < 10**8, "Unsupported numeric range")
        require(d.as_tuple().exponent >= -150, "Too many decimal places")
    x, y, t = map(Fraction, (vx, vy, period))
    h = Fraction(1, 1 << radius_bits)
    e = Fraction(5, 2) - 3 * ((x + h) ** 2 + (y + h) ** 2)
    require(min(x, y) > h and e > 0, "Cell crosses the physical domain boundary")
    require(kernel.is_file(), "Run build.sh first")
    proc = subprocess.run(
        [kernel, vx, vy, str(radius_bits), period], capture_output=True, text=True
    )
    if proc.returncode == 2:
        raise ValueError(proc.stderr.strip())
    require(proc.returncode == 0, "Abnormal kernel exit")
    rows = proc.stdout.splitlines()
    require(len(rows) == 4 and rows[-1] == "success", "Missing native result")
    step_count = int(rows[2].split()[-1])
    time = bounds(rows[0].split()[1:])
    distance = bounds(rows[1].split()[1:])
    require(
        rows[0].startswith("duration ")
        and rows[1].startswith("distance ")
        and rows[2].startswith("steps ")
        and time[0] > 0
        and distance[0] > 0
        and step_count > 0,
        "Malformed uniform bound",
    )
    require(16 * time[0] ** 2 * e**3 >= t**2, "Time horizon too short")
    return dict(
        format="trisolaris.arb-cell.v1",
        status="no_simultaneous_rest",
        model="planar Euler, three unit masses and G=1",
        input=dict(vx=vx, vy=vy, radius_bits=radius_bits, T_star_limit=period),
        vx=[str(x - h), str(x + h)],
        vy=[str(y - h), str(y + h)],
        time_through=str(time[0]),
        distance_lower=str(distance[0]),
        steps=step_count,
        native_sha256=hashlib.sha256(kernel.read_bytes()).hexdigest(),
        credit=CREDIT,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    p.add_argument("vx")
    p.add_argument("vy")
    p.add_argument("--radius-bits", type=int, required=True, help="Each axis extends by 2^-n")
    p.add_argument(
        "--through",
        required=True,
        help="Maximum normalized full period in the quarter-brake test",
    )
    p.add_argument("-o", "--output", type=Path)
    a = p.parse_args()
    try:
        result = exclude(a.vx, a.vy, a.radius_bits, a.through)
        text = json.dumps(result, sort_keys=True, allow_nan=False, indent=2) + "\n"
        if a.output:
            with a.output.open("x") as f:
                f.write(text)
        else:
            print(text, end="")
    except (ValueError, ArithmeticError, OSError) as exc:
        raise SystemExit(str(exc))
