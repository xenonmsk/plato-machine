"""Enclose a two-parameter continuation patch and invert its release-shape map."""

import argparse
import hashlib
import json
import re
import subprocess
import sys
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "arb_mass"
sys.path.insert(0, str(BASE))
from prove import CREDIT, dyadic, inspect, parse, unique  # noqa: E402
from rational import Interval as I  # noqa: E402
from rational import determinant, inverse, multiply, norm, require  # noqa: E402

NATIVE = HERE / "build" / "family"
KEYS = ("x", "y", "half")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exact_decimal(u):
    with localcontext() as context:
        context.prec = 1024
        value = format(Decimal(u.numerator) / Decimal(u.denominator), "f")
    require(Q(value) == u and len(value) < 1180, "Need a shorter terminating decimal")
    return value


def read(path):
    return json.loads(path.read_bytes(), object_pairs_hook=unique)


def inputs(release, anchor):
    report = inspect(release, read(anchor))
    masses = report["release"]["masses"]
    require(Q(masses[0]) == 1, "This chart requires first mass one")
    _, balls = parse(report["output"])
    center = [balls[k].lo for k in KEYS]
    values = [exact_decimal(c) for c in [center[0], center[1], 2 * center[2]]] + masses[1:]
    return report, center, values


def parse_output(raw):
    lines = raw.splitlines()
    require(lines and lines[-1] == "success", "Unfinished flow")
    integers = {}
    intervals = {}
    for line in lines[:-1]:
        k, *v = line.split()
        require(k not in integers and k not in intervals, "Duplicate field")
        if k in ("arcs", "terminal_steps", "omitted"):
            require(len(v) == 1, "Expected one integer")
            integers[k] = int(v[0])
        else:
            require(len(v) == 4, "Missing enclosure")
            m = dyadic(*v[:2])
            radius = dyadic(*v[2:])
            intervals[k] = I(m - radius, m + radius)
    require(set(integers) == {"arcs", "terminal_steps", "omitted"}, "Missing count")
    require(
        2 <= integers["terminal_steps"] < integers["arcs"] <= 700
        and 0 <= integers["omitted"] < 4,
        "Invalid counts",
    )
    fields = {"inclusion", "lipschitz", "center_error", "distance", "lever", "mass2", "mass3"}
    fields.update(k + s for k in KEYS for s in ("", "_b", "_c", "_nominal"))
    require(set(intervals) == fields, "Unexpected fields")
    return integers, intervals


def inverse_patch(jacobian, offset, width):
    center = [[I((v.lo + v.hi) / 2) for v in row] for row in jacobian]
    det = determinant(jacobian)
    require(det.abs_lower() > 0, "Derivative determinant not separated")
    left = inverse(center)
    prod = multiply(left, jacobian)
    for i in (0, 1):
        prod[i][i] -= 1
    lip = norm(prod)
    require(lip < 1, "Cannot certify injectivity")
    slope = (1 - lip) / norm(left)
    radius = slope * width - offset
    require(radius > 0, "No guaranteed shape square")
    n = 0
    while Q(1, 2**n) >= radius:
        n += 1
    return dict(
        jacobian=[[v.endpoints() for v in row] for row in jacobian],
        determinant=det.endpoints(),
        inverse_defect=str(lip),
        lower_lipschitz=str(slope),
        shape_radius_bits=n,
        area_lower=str(Q(4, 2 ** (2 * n))),
    )


def check(report, center, massbits, raw):
    require(type(massbits) is int and 6 <= massbits <= 90, "Mass radius exponent")
    width = Q(1, 1 << massbits)
    counts, a = parse_output(raw)
    require(
        0 <= a["lipschitz"].lo and a["lipschitz"].hi <= a["inclusion"].hi < 1, "Contraction"
    )
    require(
        a["distance"].lo > 0 and a["lever"].lo > 0 and a["center_error"].lo >= 0, "Flow guards"
    )
    m = report["release"]["masses"]
    for j in (1, 2):
        z = a[f"mass{j + 1}"]
        require(
            z.lo > 0 and z.lo <= Q(m[j]) - width and Q(m[j]) + width <= z.hi, "Mass coverage"
        )
    for i, k in enumerate(KEYS):
        old = I(*report["arithmetic"]["root_box"][k])
        new = a[k + "_nominal"]
        require(old.lo < new.lo <= new.hi < old.hi, "Nominal root not identified")
        require(a[k].lo <= new.lo and new.hi <= a[k].hi, "Outside continuation tube")
    require(a["y"].lo > 0 and a["half"].lo > 0, "Initial shape or time")
    # The longest side is unique and the other sides cannot exchange.
    x, y = a["x"], a["y"]
    require(
        x.abs_lower() > 0 and (x.abs_upper() + Q(1, 2)) ** 2 + y.abs_upper() ** 2 < 1,
        "Unresolved triangle labels",
    )
    derivative = [[a[k + s] for s in ("_b", "_c")] for k in ("x", "y")]
    offset = max((a[k + "_nominal"] - center[j]).abs_upper() for j, k in enumerate(("x", "y")))
    chart = inverse_patch(derivative, offset, width)
    return dict(
        counts=counts,
        center=list(map(str, center)),
        mass_halfwidth=str(width),
        shape=chart,
        period=(a["half"] * 2).endpoints(),
        period_gradient=[(a["half" + s] * 2).endpoints() for s in ("_b", "_c")],
        separation_lower=str(a["distance"].lo),
        contraction_upper=str(a["lipschitz"].hi),
        inclusion_upper=str(a["inclusion"].hi),
    )


def assemble(release, anchor, opts, raw, native):
    report, center, values = inputs(release, anchor)
    require(re.fullmatch("[0-9a-f]{64}", native), "Executable digest")
    require(
        type(opts) is list
        and len(opts) == 4
        and opts[0] == 256
        and opts[2] in (".073", ".081")
        and opts[3] == "1.5",
        "Profile",
    )
    return dict(
        format="trisolaris.mass-shape.v1",
        credit=CREDIT,
        anchor_sha256=digest(anchor),
        release_sha256=digest(release),
        settings=opts,
        parameters=values,
        output=raw,
        native_sha256=native,
        result=check(report, center, opts[1], raw),
    )


def prove(release, anchor, opts):
    _, _, values = inputs(release, anchor)
    p = subprocess.run([NATIVE, *values, *map(str, opts)], text=True, capture_output=True)
    require(p.returncode == 0, p.stderr[-300:] or "Native process failed")
    return assemble(release, anchor, opts, p.stdout, digest(NATIVE))


def audit(release, anchor, stored):
    actual = assemble(
        release, anchor, stored["settings"], stored["output"], stored["native_sha256"]
    )
    require(
        json.dumps(stored, sort_keys=True) == json.dumps(actual, sort_keys=True),
        "Inconsistent record",
    )
    return actual


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    p.add_argument("release", type=Path)
    p.add_argument("anchor", type=Path)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--inspect", type=Path)
    mode.add_argument("--replay", type=Path)
    mode.add_argument("-o", "--output", type=Path)
    p.add_argument("--mass-bits", type=int)
    p.add_argument("--repeat", action="store_true")
    args = p.parse_args()
    if args.output:
        require(not args.output.exists(), "Choose a new output")
        k = 34 if args.mass_bits is None else args.mass_bits
        require(6 <= k <= 90, "Invalid mass exponent")
        receipt = prove(
            args.release, args.anchor, [256, k, ".073" if args.repeat else ".081", "1.5"]
        )
        with args.output.open("x") as f:
            print(json.dumps(receipt, indent=2), file=f)
    else:
        require(args.mass_bits is None and not args.repeat, "Stored settings are fixed")
        receipt = audit(args.release, args.anchor, read(args.inspect or args.replay))
        if args.replay:
            fresh = prove(args.release, args.anchor, receipt["settings"])
            require(receipt == fresh, "Replay or executable differs")
        else:
            print("Stored flow and linear bounds assumed. No integration.")
    r = receipt["result"]
    print(
        f"Mass radius {r['mass_halfwidth']}, shape radius 2^-{r['shape']['shape_radius_bits']}, {r['counts']['arcs']} arcs."
    )


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, TypeError, ArithmeticError) as err:
        raise SystemExit(str(err))
