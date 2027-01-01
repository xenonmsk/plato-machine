"""Quantify the stationary-action error and the two quartic-model residuals.

No search or correction. The classification is conditional on the recorded
interval flights. Comparing with a winding vector does not prove that winding.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from fractions import Fraction as Q
from pathlib import Path

from clock import (
    CREDIT,
    HERE,
    ROOT,
    VERIFIER,
    Box,
    enclose_time,
    energy,
    from_receipt,
    require,
    sign,
    verifier,
)
from tube import unique, unpack, window

PREDICTION = HERE.parent / "plan.json"
PLAN_SHA = "805391269b4aac50f7c2086d5adb44c71e1c605bafee46bfa27f4e0a8f81556f"
PARENT = ROOT / "verification/normal_form/roots/S2.json"
INPUT = VERIFIER / "examples/inputs/S2.json"
RESULT = ROOT / "verification/normal_form/result.json"
SCALE = 10**55


def outward(z):
    return [math.floor(z.lo * SCALE), math.ceil(z.hi * SCALE)]


def interval(pair, scale):
    return Box(Q(pair[0], scale), Q(pair[1], scale))


def frozen(plan):
    raw = plan.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == PLAN_SHA, "different forecast")
    data = json.loads(raw, object_pairs_hook=unique)
    for path, digest in data["source"].items():
        require(
            hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == digest,
            "forecast dependency changed",
        )
    return data


def cone(modes):
    a, b = [Box(u.abs_lower(), u.abs_upper()) for u in modes]
    lo = max(a.lo, b.lo)
    hi = max(a.hi, b.hi)
    if lo >= Q(15, 10000) or hi <= Q(1, 1000000):
        return "outside"
    if lo <= Q(1, 1000000) or hi >= Q(15, 10000):
        return "unresolved"
    if 100 * b.hi < 50 * a.lo:
        return "positive"
    if 100 * b.lo > 54 * a.hi:
        return "negative"
    return "unresolved"


def normalized_modes(launch, parent, data):
    displacement = [Box(*launch[k]) - Box(*parent[k]) for k in ("x", "y")]
    return [
        sum(
            (
                interval(v, data["matrix_scale"]) * x
                for v, x in zip(row, displacement, strict=True)
            ),
            Box(0),
        )
        for row in data["modal_matrix"]
    ]


def quartic(modes, parent, masses):
    # Actions here are the squared *linear* modal coordinates.
    r = json.loads(RESULT.read_bytes(), object_pairs_hook=unique)
    x, y = (Box(*parent[k]) for k in ("x", "y"))
    e, _ = energy(x, y, [w if isinstance(w, Box) else Box(w) for w in masses])
    acts = [u.square() for u in modes]
    correction = sum(
        (
            interval(r["twist"][i][j], r["scale"]) * acts[i] * acts[j]
            for i in range(2)
            for j in range(2)
        ),
        Box(0),
    )
    return -e.sqrt() * correction / 8


def residual(actual, model):
    # Use the printed, outward-rounded inputs to keep every displayed digit
    # and gap independently checkable by integer arithmetic.
    x, y = outward(actual), outward(model)
    left, right = x[0] - y[1], x[1] - y[0]
    maximum = max(abs(left), abs(right))
    distance = max(0, y[0], -y[1])
    return dict(
        model=y,
        signed_error=[left, right],
        absolute_error_upper=maximum,
        sign_margin_lower=distance - maximum,
        margin_positive=distance > maximum,
    )


def evaluate(launch, receipt, q, target, *, plan=PREDICTION, verify_marks=True):
    """Take launch and receipt Paths, a frozen q and its original target side."""
    from prove import parse

    plan = frozen(Path(plan))
    require(type(q) is int and q > 0 and not q % 2, "positive even q required")
    require(target in ("positive", "negative"), "invalid forecast side")
    rows = [row for row in plan["table"] if row["q"] == q]
    require(len(rows) == 1, "not in forecast")
    cell = rows[0][target]
    masses, initial, source = from_receipt(Path(launch), Path(receipt))
    parent_mass, base, parent_source = from_receipt(INPUT, PARENT)
    require(masses == parent_mass == list(map(Q, plan["masses"])), "ordered masses differ")
    raw = Path(receipt).read_bytes()
    require(hashlib.sha256(raw).hexdigest() == source["source_sha256"], "receipt changed")
    proof = json.loads(raw, object_pairs_hook=unique)
    if verify_marks:
        events = verifier("return_event_check", "return_events/events.py")
        require("event_log" in proof, "an event record is required to verify q")
        checked = events.check(proof["event_log"], proof)
        require(
            checked["least_marked_period"] == q and checked["chi"] == 1,
            "different primitive clock",
        )
    _, v = parse(proof["output"])
    r = Q(source["radius"])
    mb = proof["parameters"][6]
    require(type(mb) is int and (mb == 0 or 310 <= mb <= 500), "outside parent mass domain")
    dm = Q(1, 1 << mb) if mb else Q(0)
    domain = [Box(m - dm, m + dm) for m in masses]
    p = json.loads(PARENT.read_bytes(), object_pairs_hook=unique)

    def restrict(input_record, balls, radius):
        z, h, _, *rest = unpack(balls, [radius] * 3, masses)
        for i, (mass, bb) in enumerate(
            zip(domain, input_record["arithmetic"]["mass_box"], strict=True)
        ):
            raw = balls[f"mass{i + 1}"]
            require(
                Q(bb[0]) <= mass.lo <= mass.hi <= Q(bb[1])
                and raw.lo <= mass.lo <= mass.hi <= raw.hi,
                "unsupported masses",
            )
        return (z, h, domain, *rest)

    inputs = restrict(proof, v, r)
    if mb:
        _, bv = parse(p["output"])
        base = enclose_time(*restrict(p, bv, Q(parent_source["radius"])))
        initial = enclose_time(*inputs)
    ode = window(*inputs)
    require(ode["outcome"] != "excluded", "inconsistent rest inclusion")
    child_time = initial["half_intersection"]
    if ode["outcome"] == "unique_rest":
        child_time = Box(*ode["half_joint"])
    actual = (2 * child_time) / q - base["half_intersection"]
    center_only = initial["center_value"] * 2 / q - base["center_value"]
    remainder = initial["remainder"] * 2 / q - base["remainder"]
    require(actual.overlaps(center_only + remainder), "inconsistent action margin")
    parent = p["arithmetic"]["root_box"]
    location = normalized_modes(proof["arithmetic"]["root_box"], parent, plan)
    where = cone(location)
    lead = quartic(location, parent, domain)
    lattice = interval(cell["model_shift"], cell["scale"])
    if where in ("positive", "negative"):
        require(sign(lead) == (1 if where == "positive" else -1), "quartic versus cone")
    a = outward(actual)
    return dict(
        credit=CREDIT,
        format="trisolaris.clock-model-comparison.v1",
        hypotheses="Stored interval flow and derivative bounds. No fresh integration.",
        source_sha256=source["source_sha256"],
        input_sha256=source["input_sha256"],
        parent_sha256=parent_source["source_sha256"],
        plan_sha256=PLAN_SHA,
        energy=-1,
        mass_radius_bits=mb,
        mass_box=[m.endpoints() for m in domain],
        q=q,
        chi=1,
        clock_verified_from_stored_events=verify_marks,
        forecast_side=target,
        forecast_winding=cell["k"],
        winding_established_here=False,
        scale=SCALE,
        launch_linear_modes=[outward(t) for t in location],
        window=where,
        stationary_center=outward(center_only),
        stationary_remainder=outward(remainder),
        simple_clock=outward(initial["half_direct"] * 2 / q - base["half_direct"]),
        stationary_clock=outward(initial["half_action"] * 2 / q - base["half_action"]),
        root_recheck=ode["outcome"],
        shift=a,
        shift_sign=(1 if a[0] > 0 else -1 if a[1] < 0 else 0),
        frozen_prediction=residual(actual, lattice),
        launch_quartic=residual(actual, lead),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    p.add_argument("launch", type=Path)
    p.add_argument("receipt", type=Path)
    p.add_argument("q", type=int)
    p.add_argument("target", choices=("positive", "negative"))
    p.add_argument(
        "--assume-q",
        action="store_true",
        help="skip the marker check and report a conditional shift only",
    )
    p.add_argument("-o", "--output", type=Path)
    a = p.parse_args()
    report = evaluate(a.launch, a.receipt, a.q, a.target, verify_marks=not a.assume_q)
    body = json.dumps(report, indent=2)
    if a.output:
        with a.output.open("x") as f:
            print(body, file=f)
    else:
        print(body)


if __name__ == "__main__":
    main()
