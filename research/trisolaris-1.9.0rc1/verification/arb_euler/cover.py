"""Subdivide an Euler square and account for excluded and unresolved regions."""

import argparse
import json
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path

from prove import CREDIT, require, unique
from region import exclude


def decimal(a):
    with localcontext() as ctx:
        ctx.prec = 300
        s = format(Decimal(a.numerator) / Decimal(a.denominator), "f")
    require(Q(s) == a and len(s) < 100, "Centre is not a supported decimal")
    return s


def parameters(vx, vy, bits, period, depth):
    require(
        type(bits) is int
        and type(depth) is int
        and 3 <= bits <= 120
        and 0 <= depth <= 8
        and bits + depth <= 120,
        "Grid configuration",
    )
    for n in (vx, vy, period):
        require(type(n) is str and len(n) <= 80, "Use a decimal string")
        v = Decimal(n)
        require(
            v.is_finite()
            and Decimal("1e-80") < v < 10**8
            and abs(v.as_tuple().exponent) <= 150,
            "Decimal range",
        )
    x, y = Q(vx), Q(vy)
    h = Q(1, 1 << bits)
    require(
        x > h and y > h and 3 * ((x + h) ** 2 + (y + h) ** 2) < Q(5, 2),
        "Square must be inside the velocity domain",
    )
    return x, y


def children(x, y, b):
    d = Q(1, 1 << (b + 1))
    return [(x + i * d, y + j * d, b + 1) for i in (-1, 1) for j in (-1, 1)]


def run(vx, vy, bits, period, depth):
    x, y = parameters(vx, vy, bits, period, depth)
    entries = []

    def visit(x, y, b, key):
        try:
            success = exclude(decimal(x), decimal(y), b, period)
        except ValueError as exc:
            if b == bits + depth:
                entries.append(dict(key=key, reason=str(exc), status="unresolved"))
            else:
                for i, params in enumerate(children(x, y, b)):
                    visit(*params, key + str(i))
        else:
            entries.append(dict(key=key, proof=success, status="excluded"))

    visit(x, y, bits, "")
    result = dict(
        format="trisolaris.euler-cover.v1",
        credit=CREDIT,
        square=dict(vx=vx, vy=vy, bits=bits, period=period, depth=depth),
        leaves=entries,
    )
    result["summary"] = review(result)
    return result


def review(report):
    require(report["format"] == "trisolaris.euler-cover.v1", "Unknown format")
    spec = report["square"]
    x, y = parameters(**spec)
    bits = spec["bits"]
    entries = {r["key"]: r for r in report["leaves"]}
    require(len(entries) == len(report["leaves"]), "Duplicate leaf")
    positives = 0

    def inspect(x, y, b, key):
        nonlocal positives
        if key not in entries:
            require(b < bits + spec["depth"], "Missing leaf")
            return sum(inspect(*a, key + str(i)) for i, a in enumerate(children(x, y, b)))
        r = entries.pop(key)
        if r["status"] == "unresolved":
            require(
                "proof" not in r and r["reason"] and b == bits + spec["depth"],
                "Inconsistent unresolved leaf",
            )
            return Q(0)
        require(r["status"] == "excluded", "Unknown leaf")
        p = r["proof"]
        require(
            p["status"] == "no_simultaneous_rest" and p["format"] == "trisolaris.arb-cell.v1",
            "Missing cell test",
        )
        h = Q(1, 1 << b)
        require(
            p["input"]
            == dict(vx=decimal(x), vy=decimal(y), radius_bits=b, T_star_limit=spec["period"]),
            "Different cell",
        )
        require(
            list(map(Q, p["vx"])) == [x - h, x + h] and list(map(Q, p["vy"])) == [y - h, y + h],
            "Inconsistent endpoints",
        )
        e = Q(5, 2) - 3 * ((x + h) ** 2 + (y + h) ** 2)
        t = Q(p["time_through"])
        require(
            e > 0
            and t > 0
            and 16 * t * t * e**3 >= Q(spec["period"]) ** 2
            and Q(p["distance_lower"]) > 0,
            "Insufficient horizon",
        )
        positives += 1
        return 4 * h * h

    area = inspect(x, y, bits, "")
    require(not entries, "Overlapping or unrelated leaves")
    total = Q(4, 1 << (2 * bits))
    return dict(
        excluded=positives,
        unresolved=len(report["leaves"]) - positives,
        excluded_area=str(area),
        area=str(total),
        fraction=str(area / total),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("vx", nargs="?")
    p.add_argument("vy", nargs="?")
    p.add_argument("--radius-bits", type=int)
    p.add_argument("--depth", type=int, default=3)
    p.add_argument("--through")
    p.add_argument("--inspect", type=Path)
    p.add_argument("-o", "--output", type=Path)
    o = p.parse_args()
    if o.inspect:
        z = json.loads(o.inspect.read_bytes(), object_pairs_hook=unique)
        require(review(z) == z["summary"], "Stored summary differs")
        print("Stored coverage only. No new integration.")
    else:
        require(o.output and not o.output.exists(), "Use a new output path")
        z = run(o.vx, o.vy, o.radius_bits, o.through, o.depth)
        with o.output.open("x") as f:
            print(json.dumps(z, indent=2), file=f)
    print(json.dumps(z["summary"]))
