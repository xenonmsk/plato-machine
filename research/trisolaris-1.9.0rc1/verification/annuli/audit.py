"""Verify an equal-mass virial annulus receipt or repeat its validated quarter."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "arb_mass"))
from rational import Interval as Box  # noqa: E402
from rational import multiply, norm, require  # noqa: E402

WORKER = HERE / "build/quarter"
PILOT = [(p, 1) for p in (16, 32, 64, 128, 256, 512, 65536)]
TEST = [(p, 1) for p in (1024, 2048, 4096, 8192, 16384, 32768)] + [(4097, 2), (8191, 3)]
REPEAT = [(16, 1), (512, 1), (32768, 1), (8191, 3)]
KEYS = set(
    "delta defect inner outer spin remote order peak slope sin cos binding U0 U1 left right period".split()
)
KEYS.update(f"{key}{i}" for key in ("z", "res") for i in range(4))
KEYS.update(f"{key}{i}{j}" for key in ("C", "J") for i in range(4) for j in range(4))
SCALE = 10**32


def check_args(p, n, steps, power):
    require(all(type(t) is int for t in (p, n, steps, power)), "integer parameters required")
    require(
        8 <= p <= 100000 and n != 0 and 8 * abs(n) <= p and math.gcd(p, n) == 1, "winding pair"
    )
    require(20 <= steps <= 512 and 48 <= power < 148, "profile")


def atan_inverse(m):
    vals = [Q((-1) ** j, m ** (2 * j + 1) * (2 * j + 1)) for j in range(53)]
    return Box(sum(vals[:-1]), sum(vals))


# Alternating arctangent bounds and the Machin identity.
PI = 16 * atan_inverse(5) - 4 * atan_inverse(239)


def rounded(x, scale=SCALE):
    return [math.floor(x.lo * scale), math.ceil(x.hi * scale)]


def dec(q, places=16, up=False):
    base = 10**places
    k = math.ceil(q * base) if up else math.floor(q * base)
    w, s = divmod(abs(k), base)
    return ("-" if k < 0 else "") + str(w) + "." + str(s).zfill(places)


def pair(x, places=16):
    return [dec(x.lo, places), dec(x.hi, places, True)]


def parse(raw, inputs, *, zero=False, fixed=Q(1)):
    extended = inputs[2:] == (144, 224) or inputs[2:] == [144, 224]
    if extended:
        p, n = inputs[:2]
        require(
            all(type(v) is int for v in inputs)
            and 8 <= p <= 10**15
            and 0 < 8 * abs(n) <= p
            and math.gcd(p, n) == 1,
            "extended profile",
        )
    else:
        check_args(*inputs)
    require(
        type(fixed) in (int, Q) and fixed > 0 and (not zero or fixed == 1), "mass convention"
    )
    header = (
        "zero"
        if zero
        else "quarter"
        if fixed == 1
        else f"mass_{fixed.numerator}_{fixed.denominator}"
    )
    lines = raw.splitlines()
    require(len(lines) == len(KEYS) + 2 and lines[-1] == "success", "incomplete")
    require(
        lines[0].split()
        == [header, "1", *map(str, inputs), *(["384", "40"] if extended else ["224", "22"])],
        "different input",
    )
    out = {}
    for line in lines[1:-1]:
        key, *numbers = line.split()
        require(key in KEYS and key not in out and len(numbers) == 4, "invalid field")
        require(all(1 <= len(v) <= 208 for v in numbers), "bad integer")
        m, e, r, s = [int(v, 16) for v in numbers]
        require(abs(e) < 4096 and abs(s) < 4096 and r >= 0, "bad dyadic")
        mid, rad = m * Q(2) ** e, r * Q(2) ** s
        out[key] = Box(mid - rad, mid + rad)
    require(out.keys() == KEYS, "missing field")
    return out


def intersection(x, y):
    require(x.overlaps(y), "disjoint intervals")
    return Box(max(x.lo, y.lo), min(x.hi, y.hi))


def inspect(raw, inputs, *, zero=False, fixed=Q(1)):
    p, n, steps, power = inputs
    a = parse(raw, inputs, zero=zero, fixed=fixed)

    def matrix(k):
        return [[a[f"{k}{i}{j}"] for j in range(4)] for i in range(4)]

    C = matrix("C")
    require(all(x.lo == x.hi for row in C for x in row), "inverse must be a point")
    J = multiply(C, matrix("J"))
    for i in range(4):
        J[i][i] -= 1
    delta = norm(J)
    defect = norm(multiply(C, [[a[f"res{j}"]] for j in range(4)]))
    radius = Q(1, 2**power)
    require(
        delta + defect / radius < 1 and a["delta"].hi + a["defect"].hi / radius < 1,
        "strict inclusion",
    )
    posterior = defect / (1 - delta)
    center = [a[f"z{j}"] for j in range(4)]
    require(all(z.lo == z.hi for z in center), "non-point centre")
    v, w, e, t = [z + Box(-radius, radius) for z in center]
    require(v.lo > 0 and (w * n).lo > 0 and 0 < e.lo <= e.hi < 1 and t.lo > 0, "launch branch")
    require(
        all(
            a[k].lo > 0 for k in ("inner", "outer", "spin", "remote", "order", "peak", "slope")
        ),
        "guard",
    )
    require(
        a["cos"].lo > 0
        and (a["sin"] * n).lo > 0
        and (a["cos"].square() + a["sin"].square()).contains(1),
        "orientation",
    )
    mass = Box(fixed)
    if zero:
        require(n < 0, "zero momentum needs retrograde outer motion")
        alpha = v * e.square() / (-4 * w)
        require(0 < alpha.lo <= alpha.hi < 1, "invalid mass")
        mass = 2 * alpha / (1 - alpha)
    U = intersection(a["U0"], 1 + mass * e / (1 + e / 2) + mass * e / (1 - e / 2))
    E = intersection(
        a["binding"], U - v.square() / 2 - 2 * mass * w.square() / (e.square() * (2 + mass))
    )
    require(E.lo > 0 and a["U1"].lo > 0, "energy")
    left = intersection(a["left"], 2 * E / U - 1)
    right = intersection(a["right"], 2 * E / a["U1"] - 1)
    require((left * right).hi < 0, "virial endpoints")
    k = Box(max(left.abs_lower(), right.abs_lower()), max(left.abs_upper(), right.abs_upper()))
    period = intersection(a["period"], t * (4 * (p - n)) * E * E.sqrt() / Box(2).sqrt())
    require(0 < k.lo and k.hi < 1 and period.lo > 0, "physical scales")
    oscillation = Box((a["U1"] - U).abs_lower(), (a["U1"] - U).abs_upper()) / E
    return dict(
        center=[x.lo for x in center],
        radius=radius,
        posterior=posterior,
        thickness=k,
        period=period,
        oscillation=oscillation,
        ratio=k * Q(p * p, n * n),
        bind=E,
        clearance=min(a["inner"].lo, a["outer"].lo) * E.lo,
        delta=delta,
        defect=defect,
        scaled_order=a["order"].lo,
    )


def profiles():
    for group, pairs, steps, radius in (
        ("series", PILOT + TEST, 80, 112),
        ("repeat", REPEAT, 96, 117),
    ):
        for p, n in pairs:
            for k in (n, -n):
                yield group, (p, k, steps, radius)


def calculate(args):
    check_args(*args)
    run = subprocess.run([WORKER, *map(str, args)], capture_output=True, text=True)
    require(not run.returncode and not run.stderr, run.stderr[:250] or "no witness")
    return run.stdout


def witness(key, args, text):
    return dict(
        group=key, inputs=list(args), raw=text, sha256=hashlib.sha256(text.encode()).hexdigest()
    )


def same(a, b):
    return all(
        abs(x - y) + b["posterior"] < a["radius"]
        for x, y in zip(a["center"], b["center"], strict=True)
    )


def compare(a, b):
    require(same(a, b) or same(b, a), "no common-root proof")
    require(
        all(a[key].overlaps(b[key]) for key in ("period", "thickness", "oscillation", "bind")),
        "nonoverlap",
    )


def strict_test(p, n, pos, neg):
    r = Q(n, p)
    thickness = (pos["thickness"] - neg["thickness"]) / (r**3)
    period = (neg["period"] - pos["period"]) / (PI * p * r**5)
    passed = Q(2) < thickness.lo <= thickness.hi < Q(11, 5) and Q(
        33, 100
    ) < period.lo <= period.hi < Q(35, 100)
    return dict(
        p=p,
        n=n,
        thickness_gap=pair(pos["thickness"] - neg["thickness"], 28),
        period_gap=pair(neg["period"] - pos["period"], 28),
        scaled_thickness=pair(thickness, 12),
        scaled_period=pair(period, 12),
        prespecified=(p, n) in TEST,
        passed=passed,
    )


def display(p, n, t):
    row = dict(p=p, n=n, quarter_multiplier=4 * (p - n), pilot=int((p, abs(n)) in PILOT))
    for k in ("period", "thickness", "ratio", "oscillation"):
        row[k + "_lo"], row[k + "_hi"] = pair(t[k], 22)
    row.update(clearance_lower=dec(t["clearance"]), contraction_upper=dec(t["delta"], 21, True))
    return row


def audit(rows):
    grid = {}
    for (group, args), r in zip(profiles(), rows, strict=True):
        require(r == witness(group, args, r["raw"]), "altered receipt")
        data = inspect(r["raw"], args)
        if group == "series":
            grid[args[:2]] = data
        else:
            compare(grid[args[:2]], data)
    table = [display(p, n, t) for (p, n), t in grid.items()]
    tests = [strict_test(p, n, grid[p, n], grid[p, -n]) for p, n in PILOT + TEST]
    return table, tests


def csv_text(table):
    result = io.StringIO()
    csvout = csv.DictWriter(result, fieldnames=table[0], lineterminator="\n")
    csvout.writeheader()
    csvout.writerows(table)
    return result.getvalue()


def save(folder, rows):
    table, tests = audit(rows)
    folder.mkdir()
    (folder / "receipts.json").write_text(json.dumps(rows, indent=2) + "\n")
    (folder / "orbits.csv").write_text(csv_text(table))
    (folder / "splitting.json").write_text(json.dumps(tests, indent=2) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--integrate", action="store_true")
    p.add_argument("-o", type=Path, help="write fresh receipts to a new directory")
    p.add_argument(
        "--pair", type=int, nargs=2, metavar=("P", "N"), help="new single winding pair"
    )
    args = p.parse_args()
    if args.pair:
        require(not args.integrate and not args.o, "use a single mode")
        key = tuple(args.pair) + (80, 112)
        raw = calculate(key)
        print(
            json.dumps(
                dict(
                    orbit=display(*args.pair, inspect(raw, key)),
                    receipt=witness("custom", key, raw),
                ),
                indent=2,
            )
        )
        return
    folder = HERE / "sample"
    rows = json.loads((folder / "receipts.json").read_bytes())
    table, tests = audit(rows)
    require(
        table
        and csv_text(table) == (folder / "orbits.csv").read_text()
        and tests == json.loads((folder / "splitting.json").read_bytes()),
        "tables differ",
    )
    if args.integrate:
        fresh = []
        for (group, key), old in zip(profiles(), rows, strict=True):
            raw = calculate(key)
            compare(inspect(old["raw"], key), inspect(raw, key))
            fresh.append(witness(group, key, raw))
        _, tests = audit(fresh)
        if args.o:
            save(args.o, fresh)
        print("Reintegrated and identified all local roots.")
    else:
        require(not args.o, "--integrate required")
        print("Stored ODE and slab enclosures assumed.")
    print(len(table), "orbits,", len(REPEAT) * 2, "second-mesh checks")
    print(
        sum(t["passed"] for t in tests if t["prespecified"]),
        "/",
        len(TEST),
        "held-out comparisons passed",
    )
    for t in tests:
        print(t["p"], t["n"], *t["scaled_thickness"], *t["scaled_period"])


if __name__ == "__main__":
    main()
