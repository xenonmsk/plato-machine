"""Numerical Cartesian controls by a modified midpoint extrapolation solver.
Use only local candidate records. No shooting library or comparison table is read.
Plato machine (by Konstantin Maltsev). AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2
"""

import argparse
import ctypes as C
import hashlib
import json
import math
from decimal import Decimal as D
from decimal import localcontext
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def pair(x):
    hi = float(x)
    return hi, float(x - D.from_float(hi))


def launch(node, energy, right):
    a, b, u, v, t0, t1 = map(D.from_float, node)
    require(
        t0 > 0 and t1 > 0 and all(type(v) in (float, int) and math.isfinite(v) for v in node),
        "invalid arc",
    )
    c = -a - b
    require(a < c < b, "Euler order")
    # Total L = (a-c) v + (b-c) w = 0. Use the positive velocity root.
    w = -(a - c) * v / (b - c)
    available = energy + 1 / (b - a) + 1 / (c - a) + 1 / (b - c)
    speed = (available - v * v - w * w - v * w - D("0.75") * u * u).sqrt() - u / 2
    pos = [a, b, c]
    vel = [u, v, speed, w, -u - speed, -v - w]
    if right:
        pos = [-b, -a, -c]
        vel = [speed, w, u, v, -u - speed, -v - w]
    fields = [z for p in pos for z in (p, D(0))] + vel + [t1 if right else t0, energy]
    return (C.c_double * 28)(*(v for x in fields for v in pair(x)))


def bind(path):
    f = C.CDLL(str(path.resolve())).propagate
    f.argtypes = [C.c_void_p, C.c_double, C.c_double, C.c_void_p, C.c_void_p]
    f.restype = C.c_int
    return f


def integrate(f, node, energy, right, factor, tol):
    raw = launch(node, energy, right)
    out = (C.c_double * 18)()
    word = C.create_string_buffer(256)
    code = f(raw, factor, tol, out, word)
    require(code == 0, f"unresolved flight {code}")
    require(all(math.isfinite(t) for t in out), "nonfinite state")
    z = [complex(a, b) for a, b in zip(out[:12:2], out[1:12:2], strict=True)]
    return z, word.value.decode("ascii"), out[12:]


def coords(record):
    require(
        len(record) == 3
        and all(len(p) == 2 and all(math.isfinite(float(t)) for t in p) for p in record),
        "invalid coordinates",
    )
    return [complex(float(x), float(y)) for x, y in record]


def gap(x, y):
    return max(abs(a - b) for a, b in zip(x, y, strict=True))


def compare(row, f, factor, tol):
    require(row["status"] == "numerical" and row["masses"] == [1, 1, 1], "unsupported case")
    require(row["velocities_at_both"] == [[0, 0], [0, 0], [0, 0]], "Expected two stops")
    require(row["m"] == len(row["arcs"]) and row["m"] > 0, "wrong number of arcs")
    energy = D.from_float(float(row["energy"]))
    require(energy < 0, "nonnegative energy")
    total = 2 * math.fsum(t for node in row["arcs"] for t in node[4:])
    require(abs(total / float(row["T"]) - 1) < 1e-12, "inconsistent T")
    require(
        abs(total * (-float(energy)) ** 1.5 / float(row["Ts"]) - 1) < 1e-12,
        "inconsistent T_star",
    )
    q = coords(row["q0"])
    v = [0j] * 3
    word = []
    rot = 1 + 0j
    pos = vel = 0.0
    minimum = math.inf
    drift = angular = balance = dilation = 0.0
    steps = evaluations = 0
    endings = []
    for j, node in enumerate(row["arcs"]):
        for right in (False, True):
            z, w, m = integrate(f, node, energy, right, factor, tol)
            endings.append(z)
            minimum = min(minimum, m[0])
            drift = max(drift, m[1])
            angular = max(angular, m[2])
            balance = max(balance, m[3])
            steps += int(m[4])
            evaluations += int(m[5])
            if not right:
                w = w[::-1] + "3"
            if (j + right) % 2:
                w = w.translate(str.maketrans("12", "21"))
                z = [-z[i] for i in (1, 0, 2, 4, 3, 5)]
            word.append(w)
            if not right:
                edge = (q[1] - q[0]) / (z[1] - z[0])
                rot = edge / abs(edge)
                pos = max(pos, gap(q, [a * rot for a in z[:3]]))
                vel = max(vel, gap(v, [-a * rot for a in z[3:]]))
            else:
                q = [a * rot for a in z[:3]]
                v = [a * rot for a in z[3:]]
            dilation = max(
                dilation,
                abs(sum((a.conjugate() * b).real for a, b in zip(z[:3], z[3:], strict=True))),
            )
    pos = max(pos, gap(q, coords(row["q_stop"])))
    vel = max(vel, max(map(abs, v)))
    half = "".join(word)
    good = half + half[::-1] == row["syzygy"]
    stats = dict(
        factor=factor,
        tolerance=tol,
        steps=steps,
        evaluations=evaluations,
        position_gap=pos,
        velocity_gap=vel,
        clearance_sample=minimum,
        energy_drift=drift,
        angular_momentum_drift=angular,
        centroid_balance=balance,
        dilation=dilation,
        word_equal=good,
    )
    return endings, stats


def audit(raw, f):
    row = json.loads(raw)
    with localcontext() as ctx:
        ctx.prec = 65
        end1, s1 = compare(row, f, 0.21, 2e-21)
        end2, s2 = compare(row, f, 0.13, 2e-23)
    deviation = max(gap(a, b) for a, b in zip(end1, end2, strict=True))
    reasons = []
    for s in (s1, s2):
        if max(s["position_gap"], s["velocity_gap"]) > 3e-7:
            reasons.append("physical_joint")
        if max(s["energy_drift"], s["angular_momentum_drift"], s["centroid_balance"]) > 1e-10:
            reasons.append("conservation")
        if s["dilation"] > 2e-6:
            reasons.append("dilation")
        if not s["word_equal"]:
            reasons.append("sampled_word")
        if s["clearance_sample"] < 1e-7:
            reasons.append("small_clearance")
    if deviation > 1e-8:
        reasons.append("resolution")
    return dict(
        id=row["id"],
        sha256=hashlib.sha256(raw.strip()).hexdigest(),
        numerical_pass=not reasons,
        reasons=sorted(set(reasons)),
        endpoint_discrepancy=deviation,
        checks=[s1, s2],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("data", type=Path)
    cli.add_argument("--kernel", type=Path, required=True)
    opt = cli.parse_args()
    f = bind(opt.kernel)
    for line in opt.data.read_bytes().splitlines():
        if not line.strip():
            continue
        try:
            r = audit(line, f)
        except (ArithmeticError, ValueError) as exc:
            r = {"id": json.loads(line)["id"], "numerical_pass": False, "reasons": [str(exc)]}
        print(json.dumps(r, sort_keys=True, separators=(",", ":"), allow_nan=False), flush=True)
