"""Differentiate the fixed-mass frequency condition in two independent directions."""

import argparse
import json
import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "hierarchy"))
from region import CELLS, RADII, RECORD, Box, cover, multiply, pair, require  # noqa:E402


def fields(raw):
    out = {}
    for line in raw.splitlines()[1:-1]:
        k, *a = line.split()
        require(k not in out and len(a) == 4, "malformed field")
        m, e, r, f = [int(x, 16) for x in a]
        require(abs(e) < 4096 and abs(f) < 4096 and r >= 0, "invalid ball")
        v = m * Q(2) ** e
        s = r * Q(2) ** f
        out[k] = Box(v - s, v + s)
    return out


def enclose(A, b):
    # Iterate on candidate intervals and verify exact strict containment.
    def image(z):
        return [
            u + sum(v * t for v, t in zip(row, z, strict=True))
            for row, u in zip(A, b, strict=True)
        ]

    z = b
    for _ in range(32):
        h = image(z)
        if all(a.lo < t.lo <= t.hi < a.hi for a, t in zip(z, h, strict=True)):
            return z
        scale = 10**17
        z = [
            Box(Q(math.floor(t.lo * scale) - 1, scale), Q(math.ceil(t.hi * scale) + 1, scale))
            for t in h
        ]
    s = Q(1001, 1000)
    z = [
        Box(t.lo * s, t.hi * s)
        if t.contains(0)
        else Box(t.lo - t.abs_upper() / 1000, t.hi + t.abs_upper() / 1000)
        for t in z
    ]
    require(
        all(a.lo < t.lo <= t.hi < a.hi for a, t in zip(z, image(z), strict=True)),
        "implicit derivative failed",
    )
    return z


def slopes(raw, prior, i):
    lines = raw.splitlines()
    require(lines[0] == f"sensitivity 1 {i}" and lines[-1] == "success", "cell header")
    require(tuple(map(int, prior.splitlines()[0].split()[2:])) == CELLS[4 * i], "jacobian cell")
    f = fields(raw)
    require(set(f) == {f"P{j}{k}" for j in range(4) for k in range(2)}, "bad columns")
    base = fields(prior)

    def mat(data, c, n=4):
        return [[data[f"{c}{r}{k}"] for k in range(n)] for r in range(4)]

    C = mat(base, "C")
    A = multiply(C, mat(base, "J"))
    for j, row in enumerate(A):
        for k in range(4):
            row[k] = int(j == k) - row[k]
    B = multiply(C, mat(f, "P", 2))
    v, w, m = [Box(1 - r, 1 + r) for r in RADII[:3]]
    dl = []
    for col in zip(*B, strict=True):
        dv, dw, dm, _ = enclose(A, [-x for x in col])
        dl.append(dv / v - dw / w + 2 * dm / m)
    x = 1 + dl[0]
    y = dl[1] + Box(-1, -Q(11, 12))
    require(Q(6077, 10000) < x.lo <= x.hi < Q(13913, 10000), "slope derivative")
    require(-Q(10162, 10000) < y.lo <= y.hi < -Q(9004, 10000), "mass derivative")
    return x, y


def audit(fresh=False):
    rows = json.loads(RECORD.read_bytes())
    cover(rows)
    out = []
    lower = Q(6077, 10162)
    upper = Q(13913, 9004)
    require(lower > Q(597, 1000) and upper < Q(1546, 1000), "elasticity")
    require((lower * Q(7, 48)) ** 3 * 48**2 > Q(114, 100) ** 3, "slope separation")
    for i in range(4):
        raw = (HERE / f"sample/{i}.txt").read_text()
        if fresh:
            raw = subprocess.run(
                [HERE / "build/solve", str(i)], check=True, capture_output=True, text=True
            ).stdout
        x, y = slopes(raw, rows[4 * i], i)
        out.append([pair(x, 7), pair(y, 7)])
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--integrate", action="store_true")
    print(audit(p.parse_args().integrate))
