"""Verify a symmetric equal-mass Euler start with Arb, without stored flows.

The only dynamical inputs are vx, vy and the full physical period T. Use
exact decimal strings in the chart documented in README.md. An inconclusive
test supplies no existence, instability or nonexistence claim.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
BINARY = HERE / "build" / "kernel"
# Working bits, trajectory and tangent orders, radius exponent, step proposal.
PROFILES = {
    "short": (192, 52, 32, 84, "0.065"),
    "standard": (224, 68, 42, 95, "0.055"),
    "tight": (256, 82, 50, 108, "0.05"),
    "close": (256, 88, 54, 130, "0.05"),
    "deep": (320, 100, 68, 150, "0.04"),
}
BALL_KEYS = {
    "vx",
    "vy",
    "quarter",
    "T_star",
    "contraction",
    "normalized_bound",
    "defect",
    "distance",
    "lever",
    "Dprime_upper",
    "trace",
    "trace2",
}
INT_KEYS = {"steps", "omitted", "terminal_steps", "unstable"}
CREDIT = (
    "Plato machine (by Konstantin Maltsev). AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2"
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), "Duplicate JSON field")
    return result


def read(path, row):
    raw = path.read_bytes()
    lines = raw.splitlines()
    require(1 <= row <= len(lines), "Select an existing one-based data row")
    line = lines[row - 1].strip()
    if path.suffix.lower() == ".json":
        require(row == 1, "JSON object only supports row 1")
        line = raw.strip()
    if line.startswith(b"{"):
        obj = json.loads(line, parse_float=str, parse_int=str, object_pairs_hook=unique)
        require(
            isinstance(obj, dict) and set(obj) <= {"vx", "vy", "T", "T_star", "id"},
            "Expected a plain Euler triple, with optional id and T_star",
        )
        values = [obj[k] for k in ("vx", "vy", "T")]
    else:
        values = line.decode("ascii").split()
        require(len(values) in (3, 4), "Expected vx vy T [T_star]")
        values = values[:3]
    for value in values:
        require(
            isinstance(value, str)
            and len(value) <= 550
            and re.fullmatch(
                r"[+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]{1,4})?", value
            ),
            "Use finite positive decimal values",
        )
        require(Decimal("1e-80") < Decimal(value) < 10**8, "Value outside supported range")
    x, y, t = map(Fraction, values)
    require(6 * (x * x + y * y) < 5, "Energy must be negative")
    return values, hashlib.sha256(line).hexdigest()


def dyadic(mantissa, exponent):
    # FLINT's arb_dump_str gives two (signed hexadecimal mantissa, exponent)
    # pairs. Nonzero exponents paired with a zero mantissa mark special values.
    m, e = int(mantissa, 16), int(exponent, 16)
    require((m or not e) and abs(e) <= 4096, "Unbounded or invalid dyadic")
    return m * Fraction(2) ** e


def bounds(tokens):
    require(len(tokens) == 4, "Invalid Arb ball")
    c = dyadic(*tokens[:2])
    r = dyadic(*tokens[2:])
    require(r >= 0, "Negative mantissa in Arb radius")
    return c - r, c + r


def parse(stdout, values, profile):
    rows = stdout.splitlines()
    require(rows and rows[-1] == "success", "Kernel did not complete")
    numbers, balls = {}, {}
    for line in rows[:-1]:
        k, *fields = line.split()
        require(k not in numbers and k not in balls, "Repeated kernel field")
        if k in INT_KEYS:
            require(len(fields) == 1, "Invalid integer field")
            numbers[k] = int(fields[0])
        else:
            require(k in BALL_KEYS, "Unexpected field")
            balls[k] = bounds(fields)
    require(set(numbers) == INT_KEYS and set(balls) == BALL_KEYS, "Incomplete output")
    require(
        numbers["steps"] > 0
        and numbers["omitted"] in range(4)
        and numbers["terminal_steps"] > 0,
        "Invalid trajectory record",
    )
    r = Fraction(1, 1 << PROFILES[profile][3])
    exact = []
    for k, submitted in zip(("vx", "vy", "quarter"), values, strict=True):
        low, high = balls[k]
        require(low == high and low > r, "Invalid dyadic centre")
        target = Fraction(submitted) / (4 if k == "quarter" else 1)
        require(abs(target - low) < r, "Insufficient overlap with requested start")
        exact.append(low)
    x, y, t = exact
    lo = Fraction(5, 2) - 3 * ((x + r) ** 2 + (y + r) ** 2)
    hi = Fraction(5, 2) - 3 * ((x - r) ** 2 + (y - r) ** 2)
    a, b = balls["T_star"]
    require(
        0 < lo
        and 0 < a
        and a * a <= 16 * (t - r) ** 2 * lo**3
        and b * b >= 16 * (t + r) ** 2 * hi**3,
        "Scale-invariant period did not enclose the input box",
    )
    require(
        balls["distance"][0] > 0 and balls["lever"][0] > 0 and balls["Dprime_upper"][1] < 0,
        "Insufficient geometric bound",
    )
    contraction = balls["contraction"][1]
    defect = balls["defect"][1]
    q = balls["normalized_bound"]
    require(
        0 <= contraction < 1 and defect >= 0 and q[0] <= contraction + defect / r <= q[1] < 1,
        "Failed strict inward test",
    )
    unstable = any(u > 8 or v < -8 for u, v in (balls["trace"], balls["trace2"]))
    require(numbers["unstable"] == int(unstable), "Inconsistent instability flag")
    return dict(
        full_period_is_least=True,
        linear_stability="unstable" if unstable else "unresolved",
        radius=str(r),
        box={
            k: [str(v - r), str(v + r)]
            for k, v in zip(("vx", "vy", "quarter"), exact, strict=True)
        },
        enclosures={k: [str(a), str(b)] for k, (a, b) in balls.items()},
        steps=numbers["steps"],
        omitted_velocity_index=numbers["omitted"],
        consecutive_terminal_steps=numbers["terminal_steps"],
    )


def prove(path, row=1, profile="standard", kernel=BINARY):
    values, fingerprint = read(path, row)
    require(kernel.is_file(), "Build the Arb verifier first")
    opts = PROFILES[profile]
    proc = subprocess.run([kernel, *values, *map(str, opts)], text=True, capture_output=True)
    if proc.returncode == 2:
        raise ValueError(proc.stderr.strip())
    require(proc.returncode == 0, "Abnormal native exit")
    evidence = parse(proc.stdout, values, profile)
    return dict(
        format="trisolaris.arb-euler.v1",
        status="local_interval_inclusion",
        method=profile,
        model="planar Euler, three unit masses and G=1",
        inputs=dict(zip(("vx", "vy", "T"), values, strict=True)),
        input_sha256=fingerprint,
        parameters=list(opts),
        result=evidence,
        native_sha256=hashlib.sha256(kernel.read_bytes()).hexdigest(),
        credit=CREDIT,
    )


def matches_receipt(current, stored):
    # Only the exact former credit line is also valid for earlier receipts.
    if stored.get("credit") == CREDIT.replace("machine", "Machine", 1):
        stored = dict(stored, credit=CREDIT)
    return current == stored


def main():
    cli = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    cli.add_argument("input", type=Path)
    cli.add_argument("--row", type=int, default=1)
    cli.add_argument("--profile", choices=tuple(PROFILES), default="standard")
    cli.add_argument("-o", "--output", type=Path)
    cli.add_argument("--replay", type=Path, help="Recompute and compare against this receipt")
    opt = cli.parse_args()
    try:
        result = prove(opt.input, opt.row, opt.profile)
        if opt.replay:
            expected = json.loads(opt.replay.read_bytes(), object_pairs_hook=unique)
            require(matches_receipt(result, expected), "Replay differs from the receipt")
        payload = json.dumps(result, allow_nan=False, sort_keys=True, indent=2) + "\n"
        if opt.output:
            with opt.output.open("x") as stream:
                stream.write(payload)
        else:
            print(payload, end="")
    except (ArithmeticError, ValueError, OSError, KeyError, InvalidOperation) as exc:
        raise SystemExit(str(exc))


if __name__ == "__main__":
    main()
