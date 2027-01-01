"""Classify a stored trial independently of its numerical search."""

import argparse
import json
from pathlib import Path

from transfer import (
    CREDIT,
    HERE,
    PARAMS,
    B,
    box,
    configure,
    digest,
    inputs,
    orbit_markers,
    outward,
    prediction,
    proof,
    read,
    require,
)
from trial import CAP

GRID = 10**22


def lift(row, c, target, mode=2):
    require(mode in (1, 2), "unknown mode")
    # Both brakes are in the same full-return chart for even q. Alternate
    # peaks belong to B. No reflection is attached to a full A-to-A mark.
    path = []
    for frame in row["peaks"][::2]:
        x, y, p, q = [box(v) / row["scale"] for v in frame]
        dx, dy = x - c["x"], y - c["y"]
        M, L = c["basis"], c["inverse"]
        u, v = [L[i, 0] * dx + L[i, 1] * dy for i in range(2)]
        sign = -1 if mode == 1 else 1
        imag = sign * (M[0, mode - 1] * p + M[1, mode - 1] * q) / (2 * c["e"].sqrt())
        path.append((u, v, imag) if mode == 2 else (v, u, imag))
    require(path[0][-1].is_zero() and path[-1][-1].is_zero(), "brake momentum")
    radius = box(target["radius"]) / target["scale"]

    def chamber(w):
        a, b, _ = w
        if not 100 * abs(a) < 65 * radius:
            return 0
        if 55 * radius < 100 * b < 145 * radius:
            return 1
        if 55 * radius < -100 * b < 145 * radius:
            return -1
        return 0

    def winding(values):
        z = [(v, h) for u, v, h in values]
        z += [(v, -h) for v, h in reversed(z[:-1])]
        f = (c["indices"][mode - 1] / 2).acos() / (2 * B.pi())
        angle = 2 * B.pi() * f
        sn, cs = angle.sin_cos()
        total = B(0)
        for (x, y), (u, v) in zip(z, z[1:]):
            a = x * u + y * v
            b = x * v - y * u
            require(x * x + y * y > 0, "mode unresolved")
            delta = B.atan2(b * cs - a * sn, a * cs + b * sn) / (2 * B.pi())
            require(abs(delta) < B(1) / 2, "phase cut unresolved")
            total += delta + f
        turns = total.unique_fmpz()
        require(turns is not None, "nonintegral winding")
        return int(turns)

    j = winding(path)
    require(j == winding([(u, v, -h) for u, v, h in reversed(path)]), "asymmetric lift")
    return dict(
        chambers=sorted((chamber(path[0]), chamber(path[-1]))),
        winding=j,
        brake_modes=[
            [outward(t, GRID) for t in (w[:2] if mode == 2 else w[1::-1])]
            for w in (path[0], path[-1])
        ],
    )


def evaluate(folder):
    configure()
    plan = prediction()
    require(plan == read(HERE / "plan.json"), "forecast mismatch")
    log = read(folder / "summary.json")
    require(
        log["plan"] == digest(HERE / "plan.json")
        and log["budget"] == CAP
        and log["trial"] in ("primary", "secondary")
        and log["arm"] in ("ordinary", "axis"),
        "protocol",
    )
    require((0 < log["cpu"] <= CAP) == log["within_budget"], "budget")
    if not log["within_budget"] or log["status"] != "included":
        return dict(
            status="censored" if not log["within_budget"] else log["status"], credit=CREDIT
        )
    c = inputs(read(PARAMS))
    target = plan[log["trial"]]
    root = proof.inspect(folder / "launch.json", read(folder / "proof.json"))
    q = target["q"]
    r = orbit_markers(root, q)
    info = lift(r, c, target)
    shift = box(root["arithmetic"]["T_star"]) / q - c["period"]
    a, b = target["prediction"]
    lo = B(a) / target["scale"]
    hi = B(b) / target["scale"]
    sign = "negative" if shift < 0 else "positive" if shift > 0 else "unresolved"
    passed = (
        lo <= shift <= hi
        and info["chambers"] == [-1, 1]
        and info["winding"] == target["j"]
        and r["word"] == plan["parent"]["word"] * q
    )
    return dict(
        credit=CREDIT,
        scale=GRID,
        shift=outward(shift, GRID),
        sign=sign,
        status="confirmed target" if passed else "not confirmed",
        q=q,
        spectrum=root["arithmetic"]["spectrum"]["classification"],
        word=r["word"],
        **info,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    print(json.dumps(evaluate(p.parse_args().folder), indent=2))
