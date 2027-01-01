"""Recompute action-gap diagnostics and the discriminating finite test."""

import argparse
import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

from series import coefficients, require

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "asymmetric"))
import orbit  # noqa:E402

TARGET = (5, 1, 10, 163)
FORECAST = "3bf94f32b62accca8bde67580ea6487f6ee601e338b918ec010d880b507438de"
ROOT = Q(1552, 225)


def cube_box(x):
    return orbit.Box(orbit.cube(x.lo).lo, orbit.cube(x.hi).hi)


def diagnostics(spec, positive, negative):
    a, b, c, p = spec
    M = a + b
    beta = Q(c, M + c)
    d = Q(a - b, M)
    f = orbit.cube(1 - beta)
    t = orbit.cube(Q(1, p))
    Z = (f * d / t).square()
    C0, C4, C6 = coefficients(beta, Z)
    G4 = C0 + t.square().square() * f.square() * C4
    G6 = G4 + C6 / (p * p)
    # Equality in the truncated transition model. Solve in eta = f*d/sqrt(ROOT).
    eta = f * d / orbit.Box(ROOT).sqrt()
    eta3 = eta * eta.square()
    root0 = eta3.inverse()
    _, b4, b6 = coefficients(beta, ROOT)
    root4 = root0 + Q(24, 97) * eta * f.square() * b4
    root6 = root4 + Q(24, 97) * eta3 * b6
    period_scale = orbit.PI * p * a * b * orbit.Box(Q(a * b, 2 * M)).sqrt()

    def action(period):
        return cube_box((period / period_scale).square()) * Q(3, 2)

    observed = (action(negative) - action(positive)) * Q(p**5) / beta**2
    require(observed.abs_lower() > 0, "unresolved action sign")

    def relative(model):
        t = (model - observed) / observed
        return orbit.pair(orbit.Box(t.abs_lower(), t.abs_upper()), 10)

    def stage(y, h):
        return dict(
            scaled_gap=orbit.pair(y, 13),
            relative_error=relative(y),
            threshold=orbit.pair(h, 10),
        )

    def sign(x):
        return 1 if x.lo > 0 else -1 if x.hi < 0 else 0

    if spec == TARGET:
        require(
            [sign(x) for x in (C0, G4, G6, observed)] == [1, 1, -1, -1],
            "discriminating test failed",
        )
        require(root6.hi < p < root4.lo < root0.lo, "root order")
    return dict(
        masses=list(spec[:3]),
        p=p,
        observed_gap=orbit.pair(observed, 13),
        T_minus_T_plus=orbit.pair(negative - positive, 30),
        leading=stage(C0, root0),
        fourth=stage(G4, root4),
        sixth=stage(G6, root6),
    )


def inspect(receipts, fresh=False):
    require(
        hashlib.sha256((HERE / "forecast.md").read_bytes()).hexdigest() == FORECAST,
        "different forecast",
    )
    old = json.loads((HERE.parent / "asymmetric/receipts.json").read_bytes())
    periods = {}
    for key, row in zip(orbit.profiles(), old, strict=True):
        if key[3] in orbit.PS:
            continue
        require(row == orbit.witness("half", key, row["raw"]), "archived half-turn")
        periods[key[:5]] = orbit.inspect(row["raw"], key)["T"]
    launches = []
    for n, row in zip((1, -1), receipts, strict=True):
        key = (*TARGET, n, 80, 70)
        require(row == orbit.witness("half", key, row["raw"]), "new half-turn")
        if fresh:
            replay = orbit.record(key)
            orbit.same(key, row, replay)
        result = orbit.inspect(row["raw"], key)
        periods[key[:5]] = result["T"]
        launches.append(orbit.initial(key, result))
    tests = [
        diagnostics(spec, periods[spec + (1,)], periods[spec + (-1,)])
        for spec in sorted({k[:4] for k in periods})
    ]
    return dict(comparisons=tests, launches=launches)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--integrate", action="store_true")
    args = ap.parse_args()
    result = inspect(json.loads((HERE / "receipts.json").read_bytes()), args.integrate)
    require(result == json.loads((HERE / "results.json").read_bytes()), "new output")
    print(
        "Two fresh controls matched stored roots."
        if args.integrate
        else "Stored integrations assumed."
    )
    for t in result["comparisons"]:
        print(
            t["masses"],
            t["p"],
            "scaled gap",
            *t["observed_gap"],
            "corrected error <",
            t["sixth"]["relative_error"][1],
        )


if __name__ == "__main__":
    main()
