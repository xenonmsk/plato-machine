"""Independent parameter cover with equal inner masses."""

import argparse
import json
import subprocess
from pathlib import Path

from check import (
    HERE,
    B,
    Q,
    S,
    digest,
    inputs,
    inverse,
    need,
    pi,
    prepare,
    tangent,
)
from check import R as point_radius

R = [Q(i, 65536) for i in (214, 1830, 3280, 350)]


def cubert(a):
    x, y = 0, S
    while y > x + 1:
        m = (x + y) // 2
        if Q(m, S) ** 3 <= a:
            x = m
        else:
            y = m
    need(Q(x, S) ** 3 <= a <= Q(y, S) ** 3, "cube root enclosure")
    return B(Q(x, S), Q(y, S))


def data(i, div, j, bands):
    q = 48 * div
    r = B(Q(i, q), Q(i + 1, q))
    m = 2 * i + 1
    alpha = B(Q(j, bands), Q(j + 1, bands))
    d = B(
        cubert((1 - alpha.r) * min(r.l**2, r.r**2)).l,
        cubert((1 - alpha.l) * max(r.l**2, r.r**2)).r,
    )
    return (
        "\n".join(
            a.hex_bounds() for a in [pi(), r, B(Q(m, 2 * q)), d, tangent(2 * q, m), alpha]
        )
        + "\n"
    )


def generate(i, div, j, bands):
    inp = data(i, div, j, bands)
    t = subprocess.run(
        [HERE / "build/family"], input=inp, text=True, capture_output=True, check=True
    )
    need(not t.stderr, "diagnostics")
    return dict(
        index=i,
        parts=div,
        band=j,
        bands=bands,
        request=inp,
        raw=t.stdout,
        sha256=digest(t.stdout.encode()),
    )


def ratios(record):
    raw = record["raw"]
    header, *lines, end = raw.splitlines()
    need(header == "regular 1 202 64 12 48" and end == "ok" and len(lines) == 25, "cell header")

    def get(s):
        need(len(s) <= 64 and abs(int(s, 16)) < 2**252, "dyadic overflow")
        return Q(int(s, 16), S)

    a = []
    for line in lines:
        x, y = line.split()
        a.append(B(get(x), get(y)))
    need(all(x.l > 0 for x in a[20:]), "geometry or lift lost")
    J = [a[i : i + 4] for i in range(4, 20, 4)]
    C = inverse(J)
    out = []
    for i in range(4):
        t = sum(C[i][k] * a[k] for k in range(4)).size() / R[i]
        e = sum(
            (sum(C[i][k] * J[k][j] for k in range(4)) - int(i == j)).size() * R[j] / R[i]
            for j in range(4)
        )
        out.append(t + e)
    return out


CELLS = [(i, 4, j, 4) for i in range(-4, 4) for j in range(4)]
SAMPLE = HERE / "family.json"


def audit(records):
    bounds = []
    for (i, div, j, bands), record in zip(CELLS, records, strict=True):
        need(
            [record[k] for k in ("index", "parts", "band", "bands")] == [i, div, j, bands],
            "changed partition",
        )
        need(record["request"] == data(i, div, j, bands), "different inputs")
        need(record["sha256"] == digest(record["raw"].encode()), "raw digest")
        q = ratios(record)
        need(max(q) < 1, "contraction failed")
        bounds.append(q)
    return [max(col) for col in zip(*bounds, strict=True)]


def link(row):
    p, n = row["inputs"][:2]
    r = Q(n, p)
    need(0 < abs(r) <= Q(1, 48), "outside the mass cover")
    _, center, _ = prepare(row)
    v, w, e, h = [B(z - point_radius, z + point_radius) for z in center]
    need((v - 1).size() < R[0], "inner speed")
    need((w * (1 / r) - 1).size() < R[1], "outer speed")
    d3 = Q(2, 3) * r**2
    need((1 - R[2]) ** 3 * d3 < e.l**3 <= e.r**3 < (1 + R[2]) ** 3 * d3, "initial scale")
    need((h - pi() / (2 * (1 - r))).size() < R[3], "time shift")


def main():
    import math

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--integrate", action="store_true")
    cli.add_argument("-o", type=Path)
    arg = cli.parse_args()
    if arg.integrate:
        records = [generate(*x) for x in CELLS]
    else:
        need(not arg.o, "use --integrate to write")
        records = json.loads(SAMPLE.read_text())
    maxima = audit(records)
    rows = [t for t in inputs()[0] if 48 * abs(t["inputs"][1]) <= t["inputs"][0]]
    for row in rows:
        link(row)
    print(
        len(rows),
        "individual boxes inside the equal-mass slice. Existence in each box uses check.py.",
    )
    if arg.o:
        with arg.o.open("x") as f:
            print(json.dumps(records, indent=2), file=f)
    elif arg.integrate:
        need(records == json.loads(SAMPLE.read_text()), "different replay")
    print("Fresh parameter cover." if arg.integrate else "Stored enclosure inputs assumed.")
    print(
        len(CELLS),
        "cells. Row upper bounds in millionths:",
        [math.ceil(x * 10**6) for x in maxima],
    )


if __name__ == "__main__":
    main()
