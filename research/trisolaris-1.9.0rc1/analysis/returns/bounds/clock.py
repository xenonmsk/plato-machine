"""A stationary-action enclosure for a time between simultaneous rests.

The interval data must cover the WHOLE specified shooting box. No trajectory
is integrated here. This calculation compares two consequences of the same
ODE bounds, conditional on the existence of a terminal rest.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
VERIFIER = ROOT / "verification" / "arb_mass"
sys.path.insert(0, str(VERIFIER))
from rational import Interval as Box  # noqa: E402
from rational import kinetic, require  # noqa: E402

CREDIT = (
    "Plato machine (by Konstantin Maltsev). AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2."
)
SCALE = 1 << 640


def enclose(a):
    return Box(Q(math.floor(a.lo * SCALE), SCALE), Q(math.ceil(a.hi * SCALE), SCALE))


def intersect(a, b):
    require(a.overlaps(b), "disjoint period bounds")
    return Box(max(a.lo, b.lo), min(a.hi, b.hi))


def ratio(a, b):
    if b.hi == b.lo:
        return None
    return str((a.hi - a.lo) / (b.hi - b.lo))


def inner(u, g, v):
    return sum((u[i] * g[i][j] * v[j] for i in range(4) for j in range(4)), Box(0))


def energy(x, y, m):
    """At rest, e=−E>0. Derivatives are in the unit-base chart."""
    a, b, c = m
    require(min(u.lo for u in m) > 0 and y.lo > 0, "invalid launch or mass")
    e, dx, dy = a * b, Box(0), Box(0)
    for h, weight in ((x + Q(1, 2), a * c), (x - Q(1, 2), b * c)):
        rr = h.square() + y.square()
        u = enclose(weight / rr.sqrt())
        e += u
        dx -= u * h / rr
        dy -= u * y / rr
    return enclose(e), [enclose(dx), enclose(dy), Box(0)]


def enclose_time(center, radii, masses, qf, vc, accel, U):
    """Bounds for ALL half-time roots inside one orthogonal shooting box.

    center: x,y,half-time. radii: the independent maximum deviations from
    this centre. Unit-base launches and ordered masses. qf and accel are
    endpoint position and acceleration throughout the entire box, vc the
    velocity at the centre and U the fixed-duration derivative over the box.
    Relative coordinates are (q1−q3,q2−q3) in x,y component order.
    """
    require(len(center) == len(radii) == len(masses) == 3, "invalid launch dimension")
    require(
        len(qf) == len(vc) == len(accel) == 4 and len(U) == 8 and all(len(r) == 8 for r in U),
        "invalid flow dimensions",
    )
    require(all(v.lo == v.hi for v in center), "centre must be a single point")
    require(
        all(type(h) in (Q, int) and h >= 0 for h in radii),
        "nonnegative rational radius required",
    )
    x, y, t = [v + Box(-h, h) for v, h in zip(center, radii, strict=True)]
    require(t.lo > 0, "time includes zero")
    e0, grad0 = energy(center[0], center[1], masses)
    e, grad = energy(x, y, masses)
    g, _ = kinetic(masses)
    # Candidate half period in the E = -1 units. D uses the unit-base endpoint.
    dilation = enclose(inner(vc, g, qf))
    stationary = enclose((center[2] * e0 + dilation) * e0.sqrt())

    # Derivatives w.r.t. x, y, and flight time. U uses relative coordinates.
    def columns(start, rate):
        return [
            [-U[i + start][j] - U[i + start][j + 2] for j in range(2)] + [rate[i]]
            for i in range(4)
        ]

    Jv = columns(4, accel)
    # dW = v^t K dQ / sqrt(e) supplies three separate consistency tests
    # even when the trial point is not a brake at arrival.
    for j, (dv, dq) in enumerate(
        zip(zip(*Jv, strict=True), zip(*columns(0, vc), strict=True), strict=True)
    ):
        r = (
            3 * center[2] * grad0[j]
            + 2 * e0 * int(j == 2)
            + 2 * inner(qf, g, dv)
            + inner(vc, g, dq)
        )
        require(r.contains(0), "endpoint variation identity failed")
    vbox = [
        v
        + Box(-1, 1)
        * sum(
            (abs_bound.abs_upper() * h for abs_bound, h in zip(row, radii, strict=True)), Q(0)
        )
        for v, row in zip(vc, Jv, strict=True)
    ]
    Jq = columns(0, vbox)
    JQ = [
        [enclose(e * u + v * dg) for u, dg in zip(row, grad, strict=True)]
        for v, row in zip(qf, Jq, strict=True)
    ]
    # The interval double integral contains Jv and JQ at different points.
    # Combine off-diagonal terms before taking magnitudes.
    B = [
        [enclose(-inner(u, g, v) / (4 * e.sqrt())) for v in zip(*JQ, strict=True)]
        for u in zip(*Jv, strict=True)
    ]
    error = Box(0)
    for i, h in enumerate(radii):
        error += B[i][i] * Box(0, h * h)
        for j in range(i):
            k = h * radii[j]
            error += (B[i][j] + B[j][i]) * Box(-k, k)
    action = enclose(stationary + error)
    direct = enclose(t * e * e.sqrt())
    joint = intersect(action, direct)
    return dict(
        half_direct=direct,
        half_action=action,
        half_intersection=joint,
        correction=dilation,
        remainder=enclose(error),
        center_value=stationary,
    )


def sign(z):
    return 1 if z.lo > 0 else (-1 if z.hi < 0 else 0)


def compare(child, parent, q, model=None):
    """Compare periods assuming q is the primitive reflected mark count."""
    require(type(q) is int and q > 0, "positive integer mark count required")
    chi = 2 if q % 2 else 1
    n = q * chi // 2
    shifted = {
        k: child[k] / n - parent[k] for k in ("half_direct", "half_action", "half_intersection")
    }
    shift = shifted["half_intersection"]
    ans = dict(
        q=q,
        chi=chi,
        marks_to_rest=n,
        delta_direct=shifted["half_direct"].endpoints(),
        delta_action=shifted["half_action"].endpoints(),
        delta=shift.endpoints(),
        sign=sign(shift),
        marker_verified_here=False,
    )
    if model is not None:
        gap = (shift - model).abs_upper()
        ans.update(
            model=model.endpoints(),
            absolute_error_bound=str(gap),
            sign_margin=str(model.abs_lower() - gap),
            sign_controlled=gap < model.abs_lower(),
        )
    return ans


def as_text(entry):
    return {k: v.endpoints() for k, v in entry.items()} | {
        "action_width_over_direct": ratio(entry["half_action"], entry["half_direct"])
    }


def from_balls(balls, radii, masses):
    """Adapt validated fixed-mass Arb endpoint enclosures."""
    require(len(masses) == 3 and all(m > 0 for m in masses), "invalid mass triple")
    require(
        all(balls[f"mass{i + 1}"].contains(m) for i, m in enumerate(masses)), "mass mismatch"
    )
    return enclose_time(
        [balls[k] for k in ("x", "y", "half")],
        radii,
        [Box(m) for m in masses],
        [balls[k] for k in ("rx", "ry", "sx", "sy")],
        [balls[f"v{i}"] for i in range(4)],
        [balls[f"a{i}"] for i in range(4)],
        [[balls[f"U{i}{j}"] for j in range(8)] for i in range(8)],
    )


def verifier(name, filename):
    """Load a sibling checker by location and restore the caller's import path."""
    before = sys.path[:]
    try:
        spec = importlib.util.spec_from_file_location(name, VERIFIER.parent / filename)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    finally:
        sys.path[:] = before


def from_receipt(launch, receipt):
    from prove import inspect, parse, unique

    raw = receipt.read_bytes()
    obj = json.loads(raw, object_pairs_hook=unique)
    if obj.get("format") == "trisolaris.scaled-return.v1":
        inspect = verifier("return_verify", "return_proof/proof.py").inspect
    p = inspect(launch, obj)
    _, b = parse(p["output"])
    mass = list(map(Q, p["release"]["masses"]))
    r = Q(1, 1 << p["parameters"][3])
    require(
        p["least_labelled_period"] is True and p["status"] == "local_interval_inclusion",
        "missing orbit proof",
    )
    result = from_balls(b, [r] * 3, mass)
    standard = Box(*p["arithmetic"]["T_star"]) / 2
    require(result["half_intersection"].overlaps(standard), "stored period inconsistent")
    return (
        mass,
        result,
        dict(
            source_sha256=hashlib.sha256(raw).hexdigest(),
            input_sha256=p["input_sha256"],
            masses=list(map(str, mass)),
            radius=str(r),
            **as_text(result),
        ),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    p.add_argument("launch", type=Path)
    p.add_argument("receipt", type=Path)
    p.add_argument("--parent", nargs=2, type=Path, metavar=("LAUNCH", "RECEIPT"))
    p.add_argument("--q", type=int)
    p.add_argument("--model", nargs=2, type=Q, metavar=("LOW", "HIGH"))
    p.add_argument("-o", "--output", type=Path)
    args = p.parse_args()
    if bool(args.parent) != (args.q is not None) or (args.model and not args.parent):
        p.error("--parent and --q go together, including when checking --model")
    m, result, trial = from_receipt(args.launch, args.receipt)
    out = dict(
        format="trisolaris.stationary-clock.v1",
        credit=CREDIT,
        child=trial,
        scope="Nominal masses, E=-1, stored flow enclosures. No integration or marker proof.",
    )
    if args.parent:
        pm, base, source = from_receipt(*args.parent)
        require(m == pm, "ordered masses differ")
        out.update(
            parent=source,
            comparison=compare(result, base, args.q, Box(*args.model) if args.model else None),
        )
    body = json.dumps(out, indent=2, allow_nan=False)
    if args.output:
        with args.output.open("x") as f:
            print(body, file=f)
    else:
        print(body)


if __name__ == "__main__":
    main()
