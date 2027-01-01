"""Bound the separation between two invariant least periods using rational arithmetic."""

import argparse
import gzip
import json
import sys
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "verification" / "arb_chain"))
from chain import ctx, enclose, ensure, invariant, read, span  # noqa: E402
from evidence import exact, rounding  # noqa: E402
from prove import parse  # noqa: E402

PAIRS = {28: ("S0028_41_30_-1", "S0028_41_30_1"), 656: ("S0656_35_26_-1", "S0656_35_26_1")}


def contraction(w):
    radius = Q(1, 1 << w["radius_exponent"])
    post = exact(w["post_radius"])
    delta = exact(w["delta_upper"])
    eps = exact(w["defect_upper"])
    ensure(
        w["norm"] == "uniform"
        and 0 <= delta < 1
        and eps >= 0
        and eps / (1 - delta) <= post < radius,
        "Contraction or posterior bound",
    )
    return radius, post


def read_case(name, second, replay, workers):
    base = parse(
        gzip.decompress((ROOT / "atlas" / "proofs" / (name + ".json.gz")).read_bytes())
    )["witness"]
    high = parse((HERE / (name + (".second.json" if second else ".json"))).read_bytes())
    ensure(
        base["energy"] == high["energy"]
        and len(base["center"]) == len(high["center"]) == int(name.split("_")[1]),
        "Chart or energy mismatch",
    )
    radius, _ = contraction(base)
    inside, post = contraction(high)
    deviation = max(
        abs(exact(x) - exact(y))
        for a, b in zip(base["center"], high["center"], strict=True)
        for x, y in zip(a, b, strict=True)
    )
    ensure(deviation + inside < radius, "Refinement not inside the original uniqueness box")
    ensure(high["precision"] == 384, "Unexpected precision")
    ctx.prec = 384
    nodes = [[read(v) for v in row] for row in high["center"]]
    energy = read(high["energy"])
    t, ts = invariant(nodes, energy, read(high["post_radius"]))
    ensure(span(t) == high["T"] and span(ts) == high["T_star"], "Inconsistent period endpoints")
    times = [exact(x) for row in high["center"] for x in row[-2:]]
    lo = 2 * sum(times) - 4 * len(nodes) * post
    hi = 2 * sum(times) + 4 * len(nodes) * post
    a, b = map(exact, high["T_star"])
    scale = (-exact(high["energy"])) ** 3
    ensure(0 < a and a * a <= lo**2 * scale and b * b >= hi**2 * scale, "Rational period test")
    ensure(exact(base["T_star"][0]) <= a <= b <= exact(base["T_star"][1]), "Period not nested")
    if replay:
        fresh = enclose(nodes, energy, tuple(high["profile"]), high["radius_exponent"], workers)
        ensure(fresh == high, "Flow replay differs")
    return a, b, high


def check(second=False, replay=False, workers=1, parent=28):
    names = PAIRS[parent]
    ensure(not second or parent == 28, "Only row 28 has a second mesh")
    ensure(1 <= workers <= 32, "Invalid worker count")
    a, b, first = read_case(names[0], second, replay, workers)
    c, d, last = read_case(names[1], second, replay, workers)
    ensure(first["energy"] == last["energy"], "Different branch energy")
    lower, upper = a - d, b - c
    ensure(0 < lower <= upper, "Periods not separated")
    if parent == 656:
        ensure(
            Q("6.95764e-41") < lower and upper < Q("6.95768e-41"), "Unexpected sign-pair bounds"
        )
    elif not second:
        ensure(
            Q("2.15409270425724e-47") < lower and upper < Q("2.15409270425726e-47"),
            "Unexpected bounds",
        )
    else:
        for key, case in zip(names, (first, last), strict=True):
            original = parse((HERE / (key + ".json")).read_bytes())
            ensure(original["center"] == case["center"], "Different centre")
            ensure(
                max(exact(original["T_star"][0]), exact(case["T_star"][0]))
                <= min(exact(original["T_star"][1]), exact(case["T_star"][1])),
                "Disjoint repeats",
            )
    with localcontext() as context:
        context.prec = 20

        def approx(q):
            return str(Decimal(q.numerator) / Decimal(q.denominator))

        return dict(
            profile=first["profile"],
            steps=[sum(s["steps"] for s in p["legs"]) for p in (first, last)],
            T_minus=rounding(first["T_star"], 86),
            T_plus=rounding(last["T_star"], 86),
            gap_rational=[str(lower), str(upper)],
            gap_approx=[approx(lower), approx(upper)],
            relative_gap_approx=[approx(lower / d), approx(upper / c)],
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--parent", type=int, default=28, choices=tuple(PAIRS))
    p.add_argument("--second", action="store_true")
    p.add_argument("--replay", action="store_true")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    print(json.dumps(check(args.second, args.replay, args.workers, args.parent), indent=2))
