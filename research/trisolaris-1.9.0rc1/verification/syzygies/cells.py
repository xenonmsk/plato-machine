"""Enclose ordered, noncollision syzygies for a full rest-triangle cell."""

from __future__ import annotations

import argparse
import json
import re
import subprocess
from decimal import Decimal
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
BINARY = HERE / "build" / "prefix"
CREDIT = (
    "Plato machine (by Konstantin Maltsev) · AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2"
)
INTERVAL_KEYS = ("time", "slope", "margin", "x", "y", "I")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def unique(items):
    d = dict(items)
    require(len(d) == len(items), "Duplicate field")
    return d


def rational(s):
    require(
        type(s) is str
        and len(s) <= 150
        and re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]{1,3})?", s),
        "Expected a finite decimal string",
    )
    d = Decimal(s)
    require(
        d.is_finite() and -200 <= d.as_tuple().exponent <= 60 and abs(d) <= 10**6, "Input scale"
    )
    return Q(d)


def arguments(spec):
    require(
        set(spec) == {"x", "y", "masses", "bits", "length", "step", "profile", "mass_bits"},
        "Invalid cell parameters",
    )
    x, y = map(rational, (spec["x"], spec["y"]))
    require(type(spec["masses"]) is list and len(spec["masses"]) == 3, "Expected three masses")
    mass = list(map(rational, spec["masses"]))
    b, n, level, mb = [spec[k] for k in ("bits", "length", "profile", "mass_bits")]
    require(
        all(type(t) is int for t in (b, n, level, mb))
        and 4 <= b <= 180
        and 1 <= n <= 64
        and level in (0, 1, 2)
        and (mb == 0 or 4 <= mb <= 180),
        "Invalid bit count, word length or profile",
    )
    require(
        0 < y - Q(1, 1 << b) and abs(x) <= 10**6,
        "A strictly positively oriented release is required",
    )
    require(min(mass) > (Q(1, 1 << mb) if mb else 0), "Mass box crosses zero")
    require(Q(1, 100) <= rational(spec["step"]) <= Q(85, 1000), "Invalid step factor")
    return [
        spec["x"],
        spec["y"],
        *spec["masses"],
        str(b),
        str(n),
        spec["step"],
        str(level),
        str(mb),
    ]


def endpoint(m, e):
    m, e = int(m, 16), int(e, 16)
    require((m or not e) and abs(e) < 8192, "Nonfinite Arb output")
    return m * Q(2) ** e


def parse_ball(text, name):
    a = text.split()
    require(len(a) == 5 and a[0] == name, "Wrong native quantity")
    center, radius = endpoint(*a[1:3]), endpoint(*a[3:])
    require(radius >= 0, "Negative radius")
    return [str(center - radius), str(center + radius)]


def interval(values):
    require(
        type(values) is list and len(values) == 2 and all(type(t) is str for t in values),
        "Expected two rational endpoints",
    )
    a, b = map(Q, values)
    require(a <= b, "Invalid interval")
    return a, b


def square(pair):
    a, b = pair
    return (0 if a <= 0 <= b else min(a * a, b * b), max(a * a, b * b))


def inspect(r):
    """Check stored constraints only. Complete geometry requires integration."""
    spec = r["input"]
    arguments(spec)
    require(r["format"] == "trisolaris.syzygy-cell.v1", "Wrong format")
    require(
        interval(r["potential"])[0] > 0 and interval(r["clearance"])[0] > 0,
        "Nonpositive geometric bound",
    )
    require(
        type(r["events"]) is list and len(r["events"]) == spec["length"], "Incomplete prefix"
    )
    word = ""
    last = 0
    previous = Q(0)
    for event in r["events"]:
        require(
            type(event["step"]) is int and last < event["step"] <= 30000, "Wrong order of steps"
        )
        require(
            type(event["middle"]) is int and event["middle"] in (1, 2, 3), "Bad physical label"
        )
        word += str(event["middle"])
        z = {k: interval(event[k]) for k in INTERVAL_KEYS}
        require(
            z["time"][0] > previous
            and z["slope"][0] > 0
            and z["margin"][0] > 0
            and z["I"][0] > 0,
            "Unresolved transverse crossing",
        )
        x, y = map(square, (z["x"], z["y"]))
        require(
            x[0] + y[0] <= z["I"][1] ** 2 and z["I"][0] ** 2 <= x[1] + y[1],
            "Incompatible squared size",
        )
        previous = z["time"][1]
        last = event["step"]
    require(r["word"] == word, "Label sequence differs")
    return word


def compute(spec, kernel=BINARY):
    args = arguments(spec)
    require(kernel.is_file(), "Run bash verification/syzygies/build.sh first")
    p = subprocess.run([kernel, *args], capture_output=True, text=True)
    require(p.returncode == 0, p.stderr.strip() or "Native solver did not finish")
    lines = p.stdout.splitlines()
    require(
        len(lines) == 3 + 7 * spec["length"] and lines[-1] == "success",
        "Missing native results",
    )
    events = []
    for start in range(1, len(lines) - 2, 7):
        header = lines[start].split()
        require(len(header) == 3 and header[0] == "crossing", "Malformed event")
        fields = {k: parse_ball(lines[start + 1 + j], k) for j, k in enumerate(INTERVAL_KEYS)}
        events.append(dict(middle=int(header[1]), step=int(header[2]), **fields))
    result = dict(
        format="trisolaris.syzygy-cell.v1",
        input=spec,
        native_sha256=sha256(kernel.read_bytes()).hexdigest(),
        potential=parse_ball(lines[0], "potential"),
        clearance=parse_ball(lines[-2], "clearance"),
        events=events,
        word="".join(str(e["middle"]) for e in events),
    )
    inspect(result)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    p.add_argument("x")
    p.add_argument("y")
    p.add_argument("--masses", nargs=3, default=["1", "1", "1"])
    p.add_argument("--bits", type=int, default=64, help="Position half-width is 2^-bits")
    p.add_argument(
        "--mass-bits",
        type=int,
        default=0,
        help="Mass half-width is 2^-mass-bits. Zero fixes all masses.",
    )
    p.add_argument("--length", type=int, default=3)
    p.add_argument("--step", default="0.055")
    p.add_argument("--profile", type=int, default=0)
    p.add_argument("-o", "--output", type=Path)
    a = p.parse_args()
    require(not a.output or not a.output.exists(), "Output already exists")
    args = vars(a).copy()
    args.pop("output")
    row = compute(args)
    if a.output:
        with a.output.open("x") as f:
            json.dump(row, f, indent=2, allow_nan=False)
            f.write("\n")
        print(row["word"])
    else:
        print(json.dumps(row, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, ArithmeticError, TypeError, KeyError, OSError) as exc:
        raise SystemExit("No prefix certificate: " + str(exc))
