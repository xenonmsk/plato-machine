"""Use the endpoint and derivative bounds alone to test a proposed rest box.

The bounds, their coverage and the absence of collisions are hypotheses.
The caller supplies no root, inverse, stability statement or child period.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

from clock import (
    CREDIT,
    Box,
    as_text,
    enclose,
    enclose_time,
    energy,
    intersect,
    kinetic,
    ratio,
    require,
)


def inverse_mid(a):
    """Exact Gauss-Jordan inverse. Return None if the midpoint is singular."""
    n = len(a)
    work = [
        [(x.lo + x.hi) / 2 for x in row] + [Q(i == j) for j in range(n)]
        for i, row in enumerate(a)
    ]
    for j in range(n):
        k = max(range(j, n), key=lambda i: abs(work[i][j]))
        work[j], work[k] = work[k], work[j]
        pivot = work[j][j]
        if not pivot:
            return None
        work[j] = [t / pivot for t in work[j]]
        for i in range(n):
            if i == j:
                continue
            f = work[i][j]
            work[i] = [a - f * b for a, b in zip(work[i], work[j], strict=True)]
    return [row[n:] for row in work]


def matvec(A, v):
    return [sum((a * x for a, x in zip(row, v, strict=True)), Box(0)) for row in A]


def window(center, radii, masses, qf, vc, accel, U):
    """Time, existence and exclusion tests at fixed masses, using rational boxes."""
    require(
        all(type(r) in (int, Q) and r > 0 for r in radii), "positive rational widths required"
    )
    require(all(m.lo > 0 for m in masses), "positive mass bounds required")
    require(
        len(center) == len(radii) == len(masses) == 3 and all(t.hi == t.lo for t in center),
        "bad centre",
    )
    require(
        len(qf) == len(vc) == len(accel) == 4
        and len(U) == 8
        and all(len(row) == 8 for row in U),
        "bad endpoint",
    )
    require(
        all(m.lo > 0 for m in masses) and center[1].lo > radii[1] and center[2].lo > radii[2],
        "invalid domain",
    )
    g, _ = kinetic(masses)
    m = matvec(g, qf)
    lever = [-m[1], m[0], -m[3], m[2]]
    h = [Box(-r, r) for r in radii]
    jac = [[-U[i + 4][j] - U[i + 4][2 + j] for j in range(2)] + [accel[i]] for i in range(4)]
    # Checking all four residuals for exclusion needs no angular-momentum pivot.
    for i, change in enumerate(matvec(jac, h)):
        residual = vc[i] + change
        if not residual.contains(0):
            return dict(
                outcome="excluded", rule="velocity", component=i, interval=residual.endpoints()
            )

    def response(outcome, **kw):
        clock = enclose_time(center, radii, masses, qf, vc, accel, U)
        return dict(outcome=outcome, clock=as_text(clock), **kw)

    best = None
    for pivot in range(4):
        if lever[pivot].contains(0):
            continue
        f = [z for i, z in enumerate(vc) if i != pivot]
        J = [row for i, row in enumerate(jac) if i != pivot]
        C = inverse_mid(J)
        if C is None:
            continue
        diff = matvec(C, f)
        defect = [
            [
                Box(int(i == j)) - v
                for j, v in enumerate(matvec(list(zip(*J, strict=True)), row))
            ]
            for i, row in enumerate(C)
        ]
        width = [b.abs_upper() for b in matvec(defect, h)]
        step = [Box(-w, w) - v for w, v in zip(width, diff, strict=True)]
        for i, z in enumerate(step):
            if not z.overlaps(h[i]):
                return dict(
                    outcome="excluded",
                    rule="preconditioned",
                    pivot=pivot,
                    component=i,
                    interval=enclose(z).endpoints(),
                )
        contraction = max(w / r for w, r in zip(width, radii, strict=True))
        test = max((w + v.abs_upper()) / r for w, v, r in zip(width, diff, radii, strict=True))
        if best is None or test < best[0]:
            best = (test, pivot, contraction, step)
    if best is None:
        return response("unresolved")
    test, pivot, delta, step = best
    diagnostics = dict(
        pivot=pivot,
        contraction=enclose(Box(delta)).endpoints(),
        inclusion_test=enclose(Box(test)).endpoints(),
    )
    if test >= 1:
        return response("unresolved", **diagnostics)
    # X* - c = -C f(c) + (I - C J)(X* - c).
    x, y, t = [enclose(q + z) for q, z in zip(center, step, strict=True)]
    e, _ = energy(x, y, masses)
    direct = enclose(t * e * e.sqrt())
    output = response(
        "unique_rest",
        root_box=[z.endpoints() for z in (x, y, t)],
        half_recentered=direct.endpoints(),
        **diagnostics,
    )
    action = Box(*output["clock"]["half_action"])
    output.update(
        half_joint=intersect(direct, Box(*output["clock"]["half_intersection"])).endpoints(),
        action_width_over_recentered=ratio(action, direct),
    )
    return output


def unpack(balls, radii, masses):
    require(
        all(balls[f"mass{i + 1}"].contains(m) for i, m in enumerate(masses)), "wrong masses"
    )
    return (
        [balls[k] for k in ("x", "y", "half")],
        radii,
        [Box(m) for m in masses],
        [balls[k] for k in ("rx", "ry", "sx", "sy")],
        [balls[f"v{i}"] for i in range(4)],
        [balls[f"a{i}"] for i in range(4)],
        [[balls[f"U{i}{j}"] for j in range(8)] for i in range(8)],
    )


def encode(values):
    center, radii, masses, qf, vc, accel, U = values
    require(
        all(m.lo == m.hi for m in masses), "standalone schema requires a single mass triple"
    )
    return dict(
        format="trisolaris.endpoint-window.v1",
        center=[str(z.lo) for z in center],
        radii=list(map(str, radii)),
        masses=[str(m.lo) for m in masses],
        qf=[t.endpoints() for t in qf],
        vc=[t.endpoints() for t in vc],
        accel=[t.endpoints() for t in accel],
        U=[[t.endpoints() for t in row] for row in U],
    )


def unique(pairs):
    d = dict(pairs)
    require(len(d) == len(pairs), "duplicate field")
    return d


def decode(body):
    import re

    def read(text):
        require(
            type(text) is str and len(text) < 3072 and re.fullmatch(r"-?\d+(/\d+)?", text),
            "expected integer or rational string",
        )
        return Q(text)

    def vector(seq, n, fn):
        require(type(seq) is list and len(seq) == n, "wrong dimension")
        return list(map(fn, seq))

    def scalar(text):
        return Box(read(text))

    def interval(pair):
        return Box(*vector(pair, 2, read))

    o = json.loads(body, object_pairs_hook=unique)
    require(
        type(o) is dict
        and set(o) == {"format", "center", "radii", "masses", "qf", "vc", "accel", "U"}
        and o["format"] == "trisolaris.endpoint-window.v1",
        "bad data fields",
    )
    return (
        vector(o["center"], 3, scalar),
        vector(o["radii"], 3, read),
        vector(o["masses"], 3, scalar),
        *[vector(o[k], 4, interval) for k in ("qf", "vc", "accel")],
        vector(o["U"], 8, lambda v: vector(v, 8, interval)),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    p.add_argument("input", type=Path)
    p.add_argument("-o", "--output", type=Path)
    args = p.parse_args()
    raw = args.input.read_bytes()
    values = decode(raw)
    result = window(*values)
    report = dict(
        credit=CREDIT,
        scope="Assumes a valid collision-free flow and derivative bounds across the complete shooting window. No check of least period or marked count.",
        input_sha256=hashlib.sha256(raw).hexdigest(),
        **result,
    )
    body = json.dumps(report, indent=2)
    if args.output:
        with args.output.open("x") as f:
            print(body, file=f)
    else:
        print(body)


if __name__ == "__main__":
    main()
