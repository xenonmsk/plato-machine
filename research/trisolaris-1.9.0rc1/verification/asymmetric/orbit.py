"""Reconstruct the half-turn inclusions, scale and paired period differences."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "annuli"))
from audit import KEYS as OLD  # noqa: E402
from audit import PI, Box, check_args, multiply, norm, pair, require, witness  # noqa: E402

KEYS = (OLD - {"peak", "slope", "left", "right"}) | {
    "umin",
    "umax",
    *(f"swap{i}" for i in range(4)),
}
WORKER = HERE / "build/half"
TRIPLES = ((3, 1, 2), (3, 2, 1), (2, 1, 3))
PS = (64, 512, 4096, 32768)


def parse(raw, inputs):
    check_args(*inputs[3:])
    require(
        len(inputs) == 7 and all(type(m) is int and 0 < m <= 10000 for m in inputs[:3]),
        "mass triple",
    )
    lines = raw.splitlines()
    require(len(lines) == len(KEYS) + 2 and lines[-1] == "success", "incomplete")
    require(
        lines[0].split() == ["half", "1", *map(str, inputs), "224", "22"], "different input"
    )
    out = {}
    for line in lines[1:-1]:
        key, *numbers = line.split()
        require(key in KEYS and key not in out and len(numbers) == 4, "invalid field")
        require(all(1 <= len(v) <= 208 for v in numbers), "bad integer")
        m, e, r, s = [int(v, 16) for v in numbers]
        require(abs(e) < 4096 and abs(s) < 4096 and r >= 0, "bad dyadic")
        mid, rad = m * Q(2) ** e, r * Q(2) ** s
        out[key] = Box(mid - rad, mid + rad)
    require(out.keys() == KEYS, "missing field")
    return out


def intersection(x, y):
    require(x.overlaps(y), "disjoint intervals")
    return Box(max(x.lo, y.lo), min(x.hi, y.hi))


def inspect(raw, inputs):
    x, y, z, p, n, _, power = inputs
    M, H = x + y, x + y + z
    a = parse(raw, inputs)

    def matrix(k):
        return [[a[f"{k}{i}{j}"] for j in range(4)] for i in range(4)]

    C = matrix("C")
    require(all(x.lo == x.hi for row in C for x in row), "inverse must be a point")
    J = multiply(C, matrix("J"))
    for i in range(4):
        J[i][i] -= 1
    delta = norm(J)
    defect = norm(multiply(C, [[a[f"res{j}"]] for j in range(4)]))
    radius = Q(1, 2**power)
    require(
        delta + defect / radius < 1 and a["delta"].hi + a["defect"].hi / radius < 1,
        "strict inclusion",
    )
    posterior = defect / (1 - delta)
    center = [a[f"z{j}"] for j in range(4)]
    require(all(z.lo == z.hi for z in center), "non-point centre")
    v, w, e, t = [z + Box(-posterior, posterior) for z in center]
    require(v.lo > 0 and (w * n).lo > 0 and 0 < e.lo <= e.hi < 1 and t.lo > 0, "launch branch")
    require(all(a[k].lo > 0 for k in ("inner", "outer", "spin", "remote", "order")), "geometry")
    require(
        a["cos"].lo > 0
        and (a["sin"] * n).lo > 0
        and (a["cos"].square() + a["sin"].square()).contains(1),
        "angle",
    )
    U = intersection(
        a["U0"], x * y + e * z * (x * (1 + e * y / M).inverse() + y * (1 - e * x / M).inverse())
    )
    E = intersection(
        a["binding"], U - v.square() * x * y / 2 - w.square() * M * M * z / (e.square() * 2 * H)
    )
    low, high = a["umin"], a["umax"]
    require(0 < low.lo == low.hi < high.lo == high.hi and E.lo > 0, "potential")
    end = intersection(Box(low.lo, high.hi), a["U1"])
    U = intersection(Box(low.lo, high.hi), U)
    k = Box(
        max((2 * E / U - 1).abs_lower(), (2 * E / end - 1).abs_lower()),
        (2 * E / Box(low.lo, high.hi) - 1).abs_upper(),
    )
    period = intersection(a["period"], t * (2 * (p - n)) * E * E.sqrt() / Box(M).sqrt())
    require(0 <= k.lo <= k.hi < 1 and period.lo > 0, "invalid physical scale")
    # The opposite alignment gives a launch with reversed mass order.
    # Its binding energy changes, but the normalized period is invariant.
    V, W, F, T = [a[f"swap{j}"] for j in range(4)]
    require(V.lo > 0 and (W * n).lo > 0 and F.lo > 0 and T.lo > 0, "opposite alignment")
    U2 = x * y + F * z * (y * (1 + F * x / M).inverse() + x * (1 - F * y / M).inverse())
    E2 = U2 - V.square() * x * y / 2 - W.square() * M * M * z / (F.square() * 2 * H)
    require(
        E2.lo > 0 and period.overlaps(T * (2 * (p - n)) * E2 * E2.sqrt() / Box(M).sqrt()),
        "opposite clock",
    )
    require((2 * E2 / U2 - 1).overlaps(2 * E / end - 1), "opposite potential")
    return dict(
        k=k,
        T=period,
        launch=[v, w, e, t],
        center=[z.lo for z in center],
        radius=radius,
        posterior=posterior,
        bind=E,
        swap=[a[f"swap{j}"] for j in range(4)],
        clearance=min(a["inner"].lo, a["outer"].lo) * E.lo,
    )


THRESHOLDS = (217, 2717, 978)


def profiles():
    for masses, boundary in zip(TRIPLES, THRESHOLDS, strict=True):
        for p in (*PS, boundary, boundary + 1):
            if p in PS:
                steps, power = 112, 88 if p <= 512 else 72
            elif boundary == 217:
                steps, power = 80, 70
            else:
                steps, power = 96, 72
            for n in (1, -1):
                yield (*masses, p, n, steps, power)


def cube(q):
    """Positive cube root by bisection in dyadics."""
    require(q > 0, "positive cube root")
    a, b = 0, 1
    while b**3 < q:
        b *= 2
    for _ in range(130):
        m = Q(a + b, 2)
        if m**3 <= q:
            a = m
        else:
            b = m
    return Box(a, b)


def initial(key, t):
    a, b, c, p, n, _, _ = key
    M, H = a + b, a + b + c
    B = t["bind"]
    v, w, e, _ = t["launch"]
    x = B
    y = B / e
    vx = Box(M).sqrt() * v / B.sqrt()
    vy = Box(M).sqrt() * w / (B.sqrt() * e)

    def assemble(u, v):
        return [-v * c / H - u * b / M, -v * c / H + u * a / M, v * M / H]

    xx = assemble(x, y)
    vv = assemble(vx, vy)
    require(sum(m * q for m, q in zip(key[:3], xx, strict=True)).contains(0), "centre")
    require(sum(m * q for m, q in zip(key[:3], vv, strict=True)).contains(0), "momentum")
    potential = sum(
        key[i] * key[j] * (xx[j] - xx[i]).inverse() for i, j in [(0, 1), (1, 2), (0, 2)]
    )
    kinetic = sum(m * u.square() for m, u in zip(key[:3], vv, strict=True)) / 2
    require((kinetic - potential).contains(-1), "energy")
    angular = sum(m * q * u for m, q, u in zip(key[:3], xx, vv, strict=True))
    angular = intersection(angular, Q(a * b, M) * x * vx + Q(M * c, H) * y * vy)
    return dict(
        angular_momentum=pair(angular, 26),
        masses=[a, b, c],
        winding_12_13_23=[p, n, n],
        G=1,
        energy=-1,
        x=[pair(z, 29) for z in xx],
        vy=[pair(z, 29) for z in vv],
        y=[0] * 3,
        vx=[0] * 3,
        period=pair(t["T"], 26),
        thickness=pair(t["k"], 26),
    )


def comparison(masses, p, base, left, right):
    a, b, c = masses
    M, H = a + b, a + b + c
    # p_*^2 is rational. Distinguish an integer neighbourhood without float rounding.
    predicted = Q(1552, 225) ** 3 * Q(H, M) ** 2 * Q(M, a - b) ** 6
    require(base**2 < predicted < (base + 1) ** 2, "prediction floor")
    u = Q(1, p)
    d = Q(a - b, M)
    gamma = cube(Q(M, H))
    h = cube(u * u)
    A = gamma.square() * (Q(225, 256) * d * d)
    D = gamma * Q(c * M, a * b)
    lead = Q(c, H) * (Q(15, 16) * abs(d) * gamma * cube(u**5) + Q(7, 4) * u * u)
    T0 = PI * p * a * b * Box(Q(a * b, 2 * M)).sqrt()
    dt = right["T"] - left["T"]
    dk = left["k"] - right["k"]
    signed = dt / (T0 * Q(c, H) ** 2 * cube(u**13))
    model = -A + (Q(97, 16) - A * D / 2) * h
    bracket = -A + Q(97, 16) * h
    require((bracket.lo > 0 if p <= base else bracket.hi < 0), "wrong action sign")
    observed = 1 if dt.lo > 0 else -1 if dt.hi < 0 else 0
    return dict(
        masses=list(masses),
        p=p,
        adjacent=p not in PS,
        predicted=1 if p <= base else -1,
        observed=observed,
        passed=(observed == (1 if p <= base else -1) and dk.lo > 0),
        T_minus_T_plus=pair(dt, 29),
        k_plus_k_minus=pair(dk, 26),
        normalized_gap=pair(signed, 12),
        limit=pair(-A, 12),
        action_bracket=pair(bracket, 12),
        period_truncation=pair(model, 12),
        k_plus_over_prediction=pair(left["k"] / lead, 12),
        k_minus_over_prediction=pair(right["k"] / lead, 12),
        k_plus_over_t2=pair(left["k"] * p * p, 12),
        k_minus_over_t2=pair(right["k"] * p * p, 12),
    )


def study(rows):
    cells = {}
    launches = []
    for key, row in zip(profiles(), rows, strict=True):
        require(row == witness("half", key, row["raw"]), "witness")
        s = inspect(row["raw"], key)
        cells[key[:5]] = s
        launches.append(initial(key, s))
    table = []
    for masses, base in zip(TRIPLES, THRESHOLDS, strict=True):
        for p in (*PS, base, base + 1):
            table.append(
                comparison(masses, p, base, cells[masses + (p, 1)], cells[masses + (p, -1)])
            )
    return dict(launches=launches, comparisons=table)


def record(key):
    a, b, c, p, n, steps, power = key
    check_args(p, n, steps, power)
    require(all(type(m) is int and 0 < m <= 10000 for m in (a, b, c)), "mass triple")
    result = subprocess.run([WORKER, *map(str, key)], capture_output=True, text=True)
    require(result.returncode == 0 and not result.stderr, result.stderr[:200] or "no enclosure")
    return witness("half", key, result.stdout)


def same(key, old, new):
    u, v = (inspect(item["raw"], key) for item in (old, new))
    require(
        all(
            abs(x - y) + v["posterior"] < u["radius"]
            for x, y in zip(u["center"], v["center"], strict=True)
        ),
        "different local solution",
    )
    require(all(u[k].overlaps(v[k]) for k in ("T", "k", "bind")), "disjoint enclosures")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--solve", type=int, nargs=5, metavar=("A", "B", "C", "P", "N"))
    mode.add_argument("--integrate", action="store_true")
    cli.add_argument("--steps", type=int, default=112)
    cli.add_argument("--power", type=int, default=72)
    args = cli.parse_args()
    if args.solve:
        key = (*args.solve, args.steps, args.power)
        row = record(key)
        print(
            json.dumps(
                dict(orbit=initial(key, inspect(row["raw"], key)), receipt=row), indent=2
            )
        )
        return
    require((args.steps, args.power) == (112, 72), "custom settings require --solve")
    rows = json.loads((HERE / "receipts.json").read_bytes())
    result = study(rows)
    require(result == json.loads((HERE / "results.json").read_bytes()), "study tables differ")
    if args.integrate:
        fresh = []
        for key, old in zip(profiles(), rows, strict=True):
            v = record(key)
            same(key, old, v)
            fresh.append(v)
        result = study(fresh)
        print("Recomputed all half-turns and confirmed root identity.")
    else:
        print("Stored trajectory, tangent, geometry and potential enclosures assumed.")
    print(len(result["launches"]), "labelled periodic motions")
    for row in result["comparisons"]:
        print(
            *row["masses"],
            row["p"],
            "adjacent" if row["adjacent"] else "exploratory",
            *row["T_minus_T_plus"],
            row["passed"],
        )


if __name__ == "__main__":
    main()
