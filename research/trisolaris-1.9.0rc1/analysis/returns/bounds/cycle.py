"""Assess two cycle averages of the quartic clock at certified discrete marks."""

from __future__ import annotations

import argparse
import json
import sys
from hashlib import sha256
from pathlib import Path

from assess import (
    HERE,
    PARENT,
    PREDICTION,
    SCALE,
    cone,
    evaluate,
    frozen,
    interval,
    normalized_modes,
    quartic,
)
from clock import CREDIT, Box, Q, require, verifier
from limits import CASES, EXAMPLES
from tube import unique

sys.path.insert(0, str(HERE.parent))
import forecast as nf  # noqa: E402
from flint import acb as C  # noqa: E402
from flint import ctx  # noqa: E402

# For the explorations, the target selects a comparison in the frozen table.
# It is not an assertion that its winding was used to find the orbit.
OBSERVATIONS = CASES + (
    ("probe-223", 14, "negative"),
    ("26-negative-5", 26, "negative"),
    ("26-positive-307", 26, "positive"),
)
DIGITS = 10**35


def model():
    c = nf.coefficients()
    V = nf.CM([[c["W"][i][j,] for j in range(4)] for i in range(4)])
    inv = V.inv()
    quadratic = {m: inv * nf.CM([[c["W"][i][m]] for i in range(4)]) for m in nf.PAIRS}
    return c, inv, quadratic


def chart(c, raw, scale):
    x, y, p, r = [nf.box([Q(v, scale) for v in pair]) for pair in raw]
    return [x - c["X"], y - c["Y"], p / c["e"].sqrt(), r / c["e"].sqrt()]


def value(c, z):
    for j in (0, 2):
        require(z[j].conjugate().overlaps(z[j + 1]), "conjugate mode mismatch")
    acts = [(c["scale"][i] * abs(z[2 * i])) ** 2 for i in range(2)]
    quad = sum(c["tau"][i, j] * acts[i] * acts[j] for i in range(2) for j in range(2))
    return -c["e"].sqrt() * quad / 4


def modes(data, s):
    c, inv, quadratic = data
    v = inv * nf.CM([[x * 256] for x in s])
    z = [v[j, 0] for j in range(4)]
    # Invert to degree two as a polynomial, without assuming convergence
    # of the nonlinear inverse series at any of these points.
    w = [
        z[k] - sum((f[k, 0] * z[i] * z[j] for (i, j), f in quadratic.items()), C(0))
        for k in range(4)
    ]
    return value(c, z), value(c, w)


def case(data, label, q, side, receipt="proof.json"):
    folder = EXAMPLES / label
    path = folder / receipt
    r = evaluate(folder / "launch.json", path, q, side)
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == r["source_sha256"], "different proof")
    proof = json.loads(raw, object_pairs_hook=unique)
    event_checker = verifier("return_events", "return_events/events.py")
    events = event_checker.check(proof["event_log"], proof)
    require(events["least_marked_period"] == q and events["chi"] == 1, "wrong marked period")
    points = events["marks"]
    half = [chart(data[0], row["chart"], events["scale"]) for row in points]
    require(
        len(half) == q // 2 + 1
        and all(s[i].is_zero() for s in (half[0], half[-1]) for i in (2, 3)),
        "brake mismatch",
    )
    # Reverse a physical mark by changing both momenta. Exclude both
    # endpoints since they were already counted in the first half.
    samples = half + [[x, y, -p, -w] for x, y, p, w in reversed(half[1:-1])]
    require(len(samples) == q, "incomplete period")
    linear, z = zip(*(modes(data, s) for s in samples), strict=True)
    for a in (linear, z):
        require(all(a[i].overlaps(a[q - i]) for i in range(1, q // 2)), "reversal")
    d = interval(r["shift"], SCALE)
    observed = nf.box([d.lo, d.hi])
    cross = interval(r["launch_quartic"]["model"], SCALE)
    require(nf.box([cross.lo, cross.hi]).overlaps(linear[0]), "linear projection mismatch")

    # Check the opposite release directly in the normalized triangle chart.
    # This is a second representation of this motion, not a new root count.
    parent = json.loads(PARENT.read_bytes(), object_pairs_hook=unique)["arithmetic"]["root_box"]
    opposite = {
        k: [str(Q(t, events["scale"])) for t in pair]
        for k, pair in zip(("x", "y"), points[-1]["chart"][:2], strict=True)
    }
    opposite_modes = normalized_modes(opposite, parent, frozen(PREDICTION))
    values = quartic(opposite_modes, parent, [Box(*v) for v in events["mass_box"]])
    require(
        nf.box([values.lo, values.hi]).overlaps(linear[q // 2]), "opposite projection mismatch"
    )

    def entry(v):
        require(v.is_finite(), "invalid estimate")
        return dict(model=nf.outward(v, DIGITS), residual=nf.outward(observed - v, DIGITS))

    return dict(
        case=label,
        source_sha256=r["source_sha256"],
        q=q,
        window=r["window"],
        opposite_window=cone(opposite_modes),
        opposite_modes=[
            [int(v.lo * DIGITS // 1), int(-((-v.hi) * DIGITS // 1))] for v in opposite_modes
        ],
        shift=nf.outward(observed, DIGITS),
        launch_linear=entry(linear[0]),
        launch_quadratic=entry(z[0]),
        opposite_linear=entry(linear[q // 2]),
        opposite_quadratic=entry(z[q // 2]),
        mean_linear=entry(sum(linear) / q),
        mean_quadratic=entry(sum(z) / q),
    )


def study():
    c = frozen(PREDICTION)
    old = ctx.prec, ctx.cap
    try:
        data = model()
        rows = [case(data, *args) for args in OBSERVATIONS]
        return dict(
            credit=CREDIT,
            plan=c["format"],
            scale=DIGITS,
            observations=rows,
            scope="Evaluation on selected closed cycles only. Stored trajectory enclosures assumed. No guarantee of transfer.",
        )
    finally:
        ctx.prec, ctx.cap = old


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    p.add_argument("-o", "--output", type=Path)
    args = p.parse_args()
    report = study()
    if args.output:
        with args.output.open("x") as f:
            print(json.dumps(report, indent=2), file=f)
    print("Case and enclosures at scale", DIGITS)
    for r in report["observations"]:
        print(r["case"], r["shift"], r["mean_linear"]["model"], r["mean_quadratic"]["model"])


if __name__ == "__main__":
    main()
