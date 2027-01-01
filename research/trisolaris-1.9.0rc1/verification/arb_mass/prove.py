"""Enclose a noncollinear, planar rest-to-rest orbit at positive masses.

Inputs use x, y and full period T in the unit-base frame. --mass-bits n
extends every mass by 2**(-n) in both directions. The optional Newton
iterations only choose a centre. A failed inclusion is inconclusive.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
from decimal import Decimal, InvalidOperation
from fractions import Fraction as Q
from pathlib import Path

from rational import Interval, require, verify

HERE = Path(__file__).resolve().parent
KERNEL = HERE / "build" / "kernel"
CREDIT = (
    "Plato machine (by Konstantin Maltsev). AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2."
)
FORMAT = "trisolaris.rest-inclusion.v1"
# Working precision, state order, variation order and mesh factor.
PROFILES = {
    "short": (224, 61, 36, ".065"),
    "medium": (246, 76, 46, ".056"),
    "asymmetric": (248, 76, 48, ".054"),
    "extended": (258, 80, 48, ".054"),
    "tight": (268, 84, 51, ".051"),
    "close": (278, 86, 54, ".05"),
    "fine": (284, 91, 56, ".049"),
    "high": (316, 102, 64, ".044"),
    "deep": (328, 105, 65, ".043"),
    "extreme": (400, 125, 79, ".040"),
}
SCALAR_KEYS = (
    {
        "x",
        "y",
        "half",
        "mass1",
        "mass2",
        "mass3",
        "contraction",
        "defect",
        "normalized_bound",
        "distance",
        "lever",
        "Dprime_upper",
        "T_star",
        "binding_energy",
        "trace",
        "trace2",
        "discriminant",
        "rx",
        "ry",
        "sx",
        "sy",
    }
    | {f"U{i}{j}" for i in range(8) for j in range(8)}
    | {f"C{i}{j}" for i in range(3) for j in range(3)}
    | {f"{a}{i}" for a in ("a", "v") for i in range(4)}
)
COUNT_KEYS = {"steps", "terminal_steps", "omitted", "unstable", "simple"}


def unique(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "Duplicate key")
    return obj


def decimal(s):
    require(
        type(s) is str
        and len(s) < 360
        and re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]{1,4})?", s),
        "Expected a finite decimal string",
    )
    d = Decimal(s)
    require(
        d.is_finite() and -350 <= d.as_tuple().exponent <= 20 and abs(d) < 10**6,
        "Unsupported decimal range",
    )
    return s


def inputs(obj):
    require(
        type(obj) is dict
        and set(obj) in ({"x", "y", "T", "masses"}, {"x", "y", "T", "masses", "G"}),
        "Expected x, y, T, masses and optional G",
    )
    require(Q(decimal(obj.get("G", "1"))) == 1, "Expected unit gravitational constant")
    require(type(obj["masses"]) is list and len(obj["masses"]) == 3, "Three masses required")
    values = list(map(decimal, [obj["x"], obj["y"], obj["T"], *obj["masses"]]))
    require(all(Q(x) > Q("1e-40") for x in values[1:]), "Require y, T and masses positive")
    return values


def settings(profile, radius, massbits, iterations):
    require(profile in PROFILES, "Unknown arithmetic profile")
    bits, n, m, step = PROFILES[profile]
    require(
        type(radius) is int and 30 <= radius < bits - 12, "Invalid shooting radius exponent"
    )
    require(
        type(massbits) is int and (massbits == 0 or 12 <= massbits < bits - 6),
        "Invalid mass exponent",
    )
    require(
        type(iterations) is int and 0 <= iterations <= 4, "Use zero to four centre corrections"
    )
    return [bits, n, m, radius, step, iterations, massbits]


def dyadic(m, e):
    a, b = int(m, 16), int(e, 16)
    require((a or not b) and abs(b) < 4096, "Nonfinite or unbounded ball")
    return a * Q(2) ** b


def parse(text):
    require(
        isinstance(text, str) and text.splitlines()[-1:] == ["success"],
        "Unfinished native calculation",
    )
    nums, balls = {}, {}
    for row in text.splitlines()[:-1]:
        k, *fields = row.split()
        require(k not in nums and k not in balls, "Repeated native field")
        if k in COUNT_KEYS:
            require(len(fields) == 1, "Wrong integer arity")
            nums[k] = int(fields[0])
        else:
            require(k in SCALAR_KEYS and len(fields) == 4, "Wrong interval field")
            c, r = dyadic(*fields[:2]), dyadic(*fields[2:])
            require(r >= 0, "Negative radius")
            balls[k] = Interval(c - r, c + r)
    require(set(nums) == COUNT_KEYS and set(balls) == SCALAR_KEYS, "Missing native fields")
    require(
        nums["steps"] > 1
        and 0 < nums["terminal_steps"] <= nums["steps"] <= 100000
        and nums["omitted"] in range(4)
        and nums["simple"] in (0, 1)
        and nums["unstable"] in (0, 1),
        "Invalid integer values",
    )
    return nums, balls


def read_release(path):
    raw = path.read_bytes()
    obj = json.loads(raw, object_pairs_hook=unique, parse_float=str, parse_int=str)
    return inputs(obj), hashlib.sha256(raw).hexdigest()


def assemble(values, source, opts, profile, raw, kernel_hash):
    require(
        type(kernel_hash) is str and re.fullmatch("[0-9a-f]{64}", kernel_hash),
        "Missing executable digest",
    )
    counts, balls = parse(raw)
    verdict = verify(balls, counts, values, opts[3], opts[6])
    return dict(
        format=FORMAT,
        credit=CREDIT,
        model="planar Newtonian, G=1, unit base, simultaneous rest",
        status="local_interval_inclusion",
        input_sha256=source,
        release=dict(x=values[0], y=values[1], T=values[2], masses=values[3:]),
        profile=profile,
        parameters=opts,
        native_sha256=kernel_hash,
        output=raw,
        counts=counts,
        arithmetic=verdict,
        least_labelled_period=True,
    )


def prove(path, profile="short", radius=85, massbits=0, iterations=2, kernel=KERNEL):
    values, fingerprint = read_release(path)
    opts = settings(profile, radius, massbits, iterations)
    require(kernel.is_file(), "Build the native verifier first")
    call = subprocess.run([kernel, *values, *map(str, opts)], text=True, capture_output=True)
    if call.returncode == 2:
        raise ValueError(call.stderr.strip())
    require(call.returncode == 0, "Abnormal native termination")
    return assemble(
        values,
        fingerprint,
        opts,
        profile,
        call.stdout,
        hashlib.sha256(kernel.read_bytes()).hexdigest(),
    )


def inspect(path, result):
    values, src = read_release(path)
    params = result["parameters"]
    profile = result["profile"]
    require(type(params) is list and len(params) == 7, "Expected seven settings")
    opts = settings(profile, params[3], params[6], params[5])
    expected = assemble(values, src, opts, profile, result["output"], result["native_sha256"])
    # Historical receipts carry the earlier capitalization. No other
    # attribution, environment or numerical field can vary during replay.
    if result.get("credit") == CREDIT.replace("machine", "Machine", 1):
        result = dict(result, credit=CREDIT)
    require(
        json.dumps(result, sort_keys=True, allow_nan=False)
        == json.dumps(expected, sort_keys=True, allow_nan=False),
        "Mismatched receipt",
    )
    return expected


def main():
    cli = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    cli.add_argument("release", type=Path)
    cli.add_argument("--profile", choices=PROFILES)
    cli.add_argument("--radius-bits", type=int)
    cli.add_argument("--mass-bits", type=int)
    cli.add_argument("--iterations", type=int)
    selector = cli.add_mutually_exclusive_group()
    selector.add_argument(
        "--inspect", type=Path, help="Check the stored algebra without integration"
    )
    selector.add_argument(
        "--replay", type=Path, help="Re-integrate and require identical results"
    )
    cli.add_argument("-o", "--output", type=Path)
    a = cli.parse_args()
    cfg = (a.profile, a.radius_bits, a.mass_bits, a.iterations)
    if a.inspect or a.replay:
        require(all(v is None for v in cfg), "Receipt specifies the profile")
        r = json.loads((a.inspect or a.replay).read_bytes(), object_pairs_hook=unique)
        check = inspect(a.release, r)
        if a.replay:
            args = r["parameters"]
            latest = prove(a.release, r["profile"], args[3], args[6], args[5])
            require(latest == check, "Recomputed proof differs from the stored record")
        else:
            print("Stored arithmetic only. No new integration.")
    else:
        require(a.output is not None, "Supply -o with a new output path")
        require(not a.output.exists(), "Output already exists")
        check = prove(
            a.release,
            *(
                default if x is None else x
                for x, default in zip(cfg, ("short", 85, 0, 2), strict=True)
            ),
        )
    if a.output:
        with a.output.open("x") as f:
            json.dump(check, f, indent=2, allow_nan=False)
            f.write("\n")
    print(
        check["status"],
        check["arithmetic"]["spectrum"]["classification"],
        "steps",
        check["counts"]["steps"],
    )


if __name__ == "__main__":
    try:
        main()
    except (
        ArithmeticError,
        ValueError,
        TypeError,
        IndexError,
        KeyError,
        InvalidOperation,
        OSError,
    ) as e:
        raise SystemExit(str(e))
