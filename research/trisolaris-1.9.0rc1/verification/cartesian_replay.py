"""Check a local witness centre with two numerical Cartesian integrations per flight."""

import argparse
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal as D
from decimal import localcontext
from pathlib import Path

from export import _check_arithmetic, _inputs, _read_witness
from geometry import S, require
from precision_check import CREDIT, difference, integrate


def launch(row, scale, right):
    """Restore a labelled Cartesian state and move to unit negative energy."""
    a, b, u, v, t0, t1 = (D(x) / S for x in row)
    w = -(2 * a + b) * v / (a + 2 * b)
    potential = 1 / (b - a) + 1 / (-2 * a - b) + 1 / (a + 2 * b)
    rad = 4 * (potential - scale) - 3 * u * u - 4 * (v * v + v * w + w * w)
    require(rad > 0, "Velocity branch lost")
    x = (rad.sqrt() - u) / 2
    if right:
        a, b, u, v, x, w = -b, -a, x, w, u, v
    speed = scale.sqrt()
    q = [a * scale, D(0), b * scale, D(0), (-a - b) * scale, D(0)]
    velocities = [c / speed for c in (u, v, x, w, -u - x, -v - w)]
    return q + velocities, (t1 if right else t0) * scale * speed


def align(reference, state, outgoing):
    """Rotate all labels by the angle between the two base edges, without scaling."""
    x, y = reference[2] - reference[0], reference[3] - reference[1]
    a, b = state[2] - state[0], state[3] - state[1]
    norm = ((x * x + y * y) * (a * a + b * b)).sqrt()
    require(norm > 0, "Zero base edge")
    c, s = (a * x + b * y) / norm, (a * y - b * x) / norm

    def rotate(row):
        return [
            w
            for u, v in zip(row[::2], row[1::2], strict=True)
            for w in (c * u - s * v, s * u + c * v)
        ]

    return rotate(state), rotate(outgoing)


def residuals(states, witness):
    """Match each joint in physical space, including velocities, at fixed energy."""
    scale = -D(witness["centre"]["E"]) / S
    first = states[0]
    previous = states[1]
    position = velocity = D(0)
    for j in range(2, len(states), 2):
        left, right = align(previous, states[j], states[j + 1])
        position = max(position, difference(previous[:6], left[:6]))
        velocity = max(velocity, difference(previous[6:], [-x for x in left[6:]]))
        previous = right
    end = previous[:6]
    if len(states) // 2 % 2:
        end = [-x for x in end[2:4] + end[:2] + end[4:]]
    discrepancy = D(0)
    for q, disks in zip((first[:6], end), witness["bounds"]["labelled_brakes"], strict=True):
        for i, (x, y, r) in enumerate(disks):
            length = (
                (q[2 * i] - D(x) * scale / S) ** 2 + (q[2 * i + 1] - D(y) * scale / S) ** 2
            ).sqrt()
            discrepancy = max(discrepancy, length - D(r) * scale / S)
    dilations = [sum(q * v for q, v in zip(row[:6], row[6:], strict=True)) for row in states]
    # The two launch dilatations at a node have opposite signs. At a
    # solution, the sum of the endpoint values also vanishes.
    duration = sum(x[4] + x[5] for x in witness["centre"]["X"]) * scale * scale.sqrt() / S
    return dict(
        joint_position=position,
        joint_velocity=velocity,
        brake_speed=max(map(abs, first[6:] + previous[6:])),
        dilation=max(map(abs, dilations)),
        virial_error=abs(sum(dilations)) / duration,
        outside_brake_disks=discrepancy,
    )


def check(witness, digits, target, workers, limit):
    require(24 <= digits <= 300 and 4 <= target <= digits - 8, "Invalid precision settings")
    require(1 <= workers <= 32 and 1 <= limit <= 200000, "Invalid worker count or step limit")
    root = witness["centre"]
    count = 2 * len(root["X"])
    with localcontext() as ctx:
        ctx.prec = digits + 65
        scale = -D(root["E"]) / S

        def flight(i):
            with localcontext(ctx):
                state, dt = launch(root["X"][i // 2], scale, i % 2)
                low, a = integrate(state, dt, digits, 0.115, limit)
                high, b = integrate(state, dt, digits + 24, 0.091, limit)
                error = max(difference(u, v) for u, v in zip(low, high, strict=True))
                return low[-1], high[-1], error, a, b

        with ThreadPoolExecutor(workers) as pool:
            rows = list(pool.map(flight, range(count)))
        residual = [residuals([row[k] for row in rows], witness) for k in (0, 1)]
        runs = [run for row in rows for run in row[3:]]
        drift = {
            k: max(x[k] for x in runs)
            for k in ("energy_error", "angular_momentum_drift", "momentum_error")
        }
        drift["mesh_disagreement"] = max(row[2] for row in rows)
        minimum = min(x["sampled_clearance"] for x in runs)
        tol = D(10) ** (-target)
        reasons = [k for k, v in drift.items() if v > tol / 10]
        reasons.extend(k for k in residual[0] if max(row[k] for row in residual) > tol)
        if minimum <= tol:
            reasons.append("unresolved_separation")
        lower = scale * witness["bounds"]["clearance_lower"] / S
        if minimum + tol < lower:
            reasons.append("clearance_conflict")
        return dict(
            status="numerical",
            passed=not reasons,
            reasons=reasons,
            units="E=-1",
            flights=count,
            working_digits=[digits, digits + 24],
            required_digits=target,
            sampled_clearance=minimum,
            witness_clearance_lower=lower,
            residuals=residual,
            **drift,
        )


def main():
    ap = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    ap.add_argument("candidates", type=Path)
    ap.add_argument("witness", type=Path)
    ap.add_argument("--digits", type=int, default=32)
    ap.add_argument("--require", type=int, default=12)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--max-steps", type=int, default=12000)
    args = ap.parse_args()
    w, sha = _read_witness(args.witness)
    _, rows = _inputs(args.candidates, {w["input_sha256"]})
    index, record = rows[w["input_sha256"]]
    _check_arithmetic(record, w)
    report = check(w, args.digits, args.require, args.workers, args.max_steps)
    report.update(input_row=index, witness_sha256=sha)
    print(json.dumps(report, default=str, allow_nan=False))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ArithmeticError, ValueError, KeyError, TypeError, IndexError, OSError) as exc:
        raise SystemExit(f"Inconclusive: {exc}") from exc
