"""Enclose Krein signs and enumerate low-order resonances of two-mode returns."""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

from flight import HERE, B, box, configure, frac, load, outward, require
from modes import eigen, reduced

EXAMPLES = HERE.parent / "arb_mass" / "examples"
SCALE = 10**45
CREDIT = (
    "Plato machine (by Konstantin Maltsev). AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2."
)


def identify(old, fresh):
    require(old["input_sha256"] == fresh["input_sha256"], "different inputs")
    before, after = old["arithmetic"], fresh["arithmetic"]

    def subset(t1, t2, strict):
        a, b = map(Q, t1)
        c, d = map(Q, t2)
        require((a < c <= d < b if strict else a <= c <= d <= b), "not nested")

    for key in ("mass_box", "root_box"):
        u, v = before[key], after[key]
        for i in range(3) if key == "mass_box" else ("x", "y", "half"):
            subset(u[i], v[i], key == "root_box")
    for v, w in zip(
        before["spectrum"]["reciprocal_indices"],
        after["spectrum"]["reciprocal_indices"],
        strict=True,
    ):
        subset(v, w, False)


def turn(z):
    # Evaluate at separate endpoints to avoid the coarse radius of a wide ball.
    a, b = map(Q, z)
    require(-2 < a <= b < 2, "not elliptic")

    def angle(t):
        return (frac(t) / 2).acos() / (2 * B.pi())

    return [outward(angle(b), SCALE)[0], outward(angle(a), SCALE)[1]]


def scan(intervals, limit):
    (a, b), (c, d) = intervals
    minimum = SCALE
    closest = None
    tested = 0
    for n in range(1, limit + 1):
        next_min = minimum
        pair = closest
        for i in range(n + 1):
            j = n - i
            for sign in [1, -1] if i * j else [1]:
                lo = i * a + j * (c if sign == 1 else -d)
                hi = i * b + j * (d if sign == 1 else -c)
                k = lo // SCALE
                gap = min(lo - k * SCALE, (k + 1) * SCALE - hi)
                if gap <= 0:
                    return dict(
                        through=n - 1,
                        tested=tested,
                        min_gap=minimum,
                        nearest=closest,
                        unresolved=[i, sign * j],
                    )
                if gap < next_min:
                    next_min, pair = gap, [i, sign * j]
        closest, minimum = pair, next_min
        tested += 2 * n
    return dict(through=limit, tested=tested, min_gap=minimum, nearest=closest, unresolved=None)


def panel(limit=256):
    configure()
    results = []
    for label in ("S1", "S2", "S3", "S4", "S5", "S6", "S7"):
        p = EXAMPLES / "proofs" / (label + ".json")
        old = load(p)
        refined = HERE / "roots" / p.name
        newer = label in {"S2", "S6"}
        proof = load(refined) if newer else old
        if newer:
            identify(old, proof)
        data = proof["arithmetic"]
        z = data["spectrum"]["reciprocal_indices"]
        _, _, areas = eigen(reduced(proof), list(map(box, z)))
        angles = list(map(turn, z))
        check = scan(angles, limit)
        require(check["through"] >= 4, "missing nonresonance")
        results.append(
            dict(
                id=label,
                refined=newer,
                sha256=hashlib.sha256((refined if newer else p).read_bytes()).hexdigest(),
                mass_bits=proof["parameters"][-1],
                indices=z,
                turns=angles,
                krein=[1 if s > 0 else -1 for s in areas],
                pairing=[outward(x, SCALE) for x in areas],
                resonance=check,
            )
        )
    return dict(
        credit=CREDIT,
        format="trisolaris.reciprocal-modes.v1",
        limit=limit,
        scale=SCALE,
        rows=results,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--limit", type=int, default=256)
    p.add_argument("-o", "--output", type=Path)
    args = p.parse_args()
    require(4 <= args.limit <= 4096, "limit outside 4 to 4096")
    result = panel(args.limit)
    if args.output:
        with args.output.open("x") as f:
            print(json.dumps(result, indent=2), file=f)
    print("Stored flow bounds assumed. No fresh flight.")
    for r in result["rows"]:
        print(
            r["id"],
            r["mass_bits"],
            r["krein"],
            r["resonance"]["through"],
            r["resonance"]["unresolved"],
        )
