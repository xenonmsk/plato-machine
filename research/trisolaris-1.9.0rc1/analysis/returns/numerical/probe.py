"""Exploratory launch shifts for q=14. Never merge these with the fixed trials."""

import argparse
import json
import math
import sys
import time
from decimal import Decimal as D
from decimal import getcontext
from pathlib import Path

import numpy as np
import s2shoot as s
from direct import PLAN, clock, cpu, write

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE))
import forecast  # noqa: E402


def chart():
    c = forecast.coefficients()
    V = np.array(
        [
            [complex(row[j,]) / 256 / float(c["scale"][j // 2]) for j in range(4)]
            for row in c["W"]
        ]
    )
    X, Y, e = [float(c[k]) for k in ("X", "Y", "e")]
    f = np.array(list(map(float, c["freq"])))
    proj = np.array([[float(c["proj"][i, j]) for j in (0, 1)] for i in (0, 1)])
    m = np.linalg.inv(V)

    def moments(x, y, record):
        a, b, d = map(float, s.MASSES)
        U = a * b + a * d / np.hypot(x + 0.5, y) + b * d / np.hypot(x - 0.5, y)
        scale = np.sqrt(U / e)
        yield (m @ np.array([x - X, y - Y, 0.0, 0.0]))[::2]
        events = record["events"]
        n = 0
        sections = []
        for r in events:
            if r["kind"].startswith("a"):
                n += 1
            elif r["kind"] == "d-" and n > 0 and n % 17 == 0:
                sections.append(r)
        if not sections or float(sections[-1]["t"]) < float(record["t"]) - 0.01:
            sections.append(record)
        for r in sections:
            st = list(map(float, r["state"]))
            x1, x2, v1, v2 = [complex(*st[j : j + 2]) for j in range(0, 8, 2)]
            u = x2 - x1
            pos = -(x1 + x2) / 2 / u
            mom = -u.conjugate() * (v1 * a + v2 * b) * d / (a + b + d) * scale
            if pos.imag < 0:
                pos = pos.conjugate()
                mom = mom.conjugate()
            w = np.array([pos.real - X, pos.imag - Y, mom.real, mom.imag])
            yield (m @ w)[::2]

    def classify(x, y, fr):
        zs = np.array(list(moments(float(x), float(y), fr)))
        shifts = np.mod(np.angle(zs[1:] / zs[:-1]) / math.tau - f + 0.5, 1) - 0.5
        winding = 2 * (shifts + f).sum(axis=0)
        return dict(
            winding=winding.tolist(),
            n=len(zs) - 1,
            max_abs=float(np.abs(zs).max()),
            margin=float(0.5 - np.abs(shifts).max()),
            endpoint=zs[-1].real.tolist(),
            start=zs[0].real.tolist(),
        )

    return X, Y, proj, classify


def seed(j, X, Y, proj, local=False):
    # An independent exploratory control on a deterministic grid with
    # nonuniform radii close to the frozen negative family.
    x0 = (0.6180339887498948 * (j // 4 + 1)) % 1
    y0 = (0.4142135623730951 * (j // 4 + 1)) % 1
    u = (1 if j % 2 == 0 else -1) * (2e-5 + 5.2e-4 * x0)
    v = (1 if j % 4 < 2 else -1) * (0.55 * abs(u) + y0 * 3e-4)
    if local:
        # Additional trials near one opposite-sign winding observation.
        # This second-stage rule was chosen after seeing the full grid.
        u = (-372 + (x0 - 0.5) * 300) * 1e-6
        v = (-249 + (y0 - 0.5) * 255) * 1e-6
    x, y = np.array([X, Y]) + proj @ np.array([u, v])
    x, y = D(str(x)), D(str(y))
    T = D("22.278528052131616") * 7 / (s.binding(x, y) ** D("1.5"))
    return x, y, T


def scan(limit, output, offset, stride, local=False, count=10000):
    t0, w0 = cpu(), time.monotonic()
    X, Y, proj, classify = chart()
    assess = clock(json.loads(PLAN.read_bytes()))
    seen = []
    hits = 0
    output.mkdir()
    with (output / "runs.jsonl").open("x", buffering=1) as f:
        for j in range(offset, min(10000, offset + count * stride), stride):
            if cpu() - t0 > limit:
                break
            start = cpu()
            z = seed(j, X, Y, proj, local)
            rec = dict(index=j, seed=z)
            try:
                raw = s.trial(*z, gradient=False)
                n = float(s.residual(raw))
                rec["before"] = n
                if n > 0.30:
                    rec["reason"] = "screen"
                else:
                    history = []
                    point = s.stage(z, "float", 12, "1e-7", history)
                    rec["iters"] = len(history)
                    if any(
                        abs(point[0] - v[0]) + abs(point[1] - v[1]) < D("1e-9") for v in seen
                    ):
                        rec["reason"] = "duplicate"
                    else:
                        seen.append(point)
                        flight = s.inspect(point, 14, "float")
                        rec.update(assess(point, 14, flight))
                        rec.update(classify(*point[:2], flight))
                        print(
                            j,
                            float(rec["shift"]),
                            rec["zone"],
                            list(map(float, rec["modes"])),
                            rec["winding"],
                            rec["n"],
                            rec["same_word"],
                            round(cpu() - t0, 2),
                            flush=True,
                        )
                        if (
                            rec["n"] == 7
                            and rec["zone"] == "negative"
                            and rec["same_word"]
                            and rec["shift"] < 0
                            and np.linalg.norm(np.array(rec["winding"]) - [9.0, 3.0]) < 0.1
                        ):
                            hits += 1
                            write(output / f"hit-{j}.json", dict(history=history, record=rec))
            except (ValueError, ArithmeticError) as exc:
                rec["reason"] = str(exc)
            rec["cpu_s"] = cpu() - start
            print(json.dumps(rec, default=str), file=f)
            if hits >= 2:
                break
    print("total", round(cpu() - t0, 3), round(time.monotonic() - w0, 3), flush=True)


if __name__ == "__main__":
    getcontext().prec = 100
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("seconds", type=float)
    p.add_argument("offset", type=int)
    p.add_argument("stride", type=int)
    p.add_argument("-o", "--output", type=Path, required=True)
    p.add_argument("--local", action="store_true")
    p.add_argument("--count", type=int, default=10000)
    opt = p.parse_args()
    scan(opt.seconds, opt.output, opt.offset, opt.stride, opt.local, opt.count)
