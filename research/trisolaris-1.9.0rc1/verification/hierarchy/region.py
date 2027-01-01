"""Validate the mass domain and count winding classes."""

import argparse
import json
import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

from law import bound, require

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "annuli"))
from audit import PI, Box, multiply, pair  # noqa:E402

RADII = [Q(i, 65536) for i in (214, 1830, 3280, 350)]
CELLS = [(48, 68, i, 8, j, 4, 214, 1830, 3280, 350) for i in range(8) for j in range(4)]
RECORD = HERE / "sample/region.json"


def verify(raw, cell):
    header, *lines, stop = raw.splitlines()
    require(
        header == "region 1 " + " ".join(map(str, cell)) and stop == "success", "slab header"
    )
    fields = set("large clear inner outer relative lift".split())
    fields.update(f"{k}{i}" for k in "frq" for i in range(4))
    fields.update(f"{k}{i}{j}" for k in "CJ" for i in range(4) for j in range(4))
    data = {}
    for s in lines:
        key, *parts = s.split()
        require(key in fields and key not in data and len(parts) == 4, "invalid record")
        m, e, r, f = map(lambda t: int(t, 16), parts)
        require(max(abs(e), abs(f)) < 4096 and r >= 0, "bad ball")
        x, y = m * Q(2) ** e, r * Q(2) ** f
        data[key] = Box(x - y, x + y)
    require(set(data) == fields, "incomplete table")

    def mat(key):
        return [[data[f"{key}{i}{j}"] for j in range(4)] for i in range(4)]

    C = mat("C")
    require(all(v.lo == v.hi for row in C for v in row), "preconditioner width")
    J = multiply(C, mat("J"))
    f = multiply(C, [[data[f"f{i}"]] for i in range(4)])
    ratios = []
    for i, r in enumerate(RADII):
        rad = data[f"r{i}"]
        require(rad.lo == rad.hi == r, "wrong radius")
        bound = f[i][0].abs_upper() + sum(
            (J[i][j] - int(i == j)).abs_upper() * RADII[j] for j in range(4)
        )
        require(bound < r and data[f"q{i}"].hi < 1, "failed parameter box")
        ratios.append(bound / r)
    for name in "clear inner outer relative lift".split():
        require(data[name].lo > 0, "geometric guard")
    require(
        data["clear"].lo > Q(958, 1000) and data["large"].hi < Q(1042, 1000), "radial bounds"
    )
    require(max(ratios) < Q(903, 1000), "contraction margin")
    return ratios


def cover(rows):
    q = [verify(row, cell) for row, cell in zip(rows, CELLS, strict=True)]
    z = bound()
    require(z["lower"] > Q(126, 100) and z["upper"] < Q(264, 100), "thickness")
    require(z["tlo2"] > Q(91, 100) ** 2 and z["thi2"] < Q(110, 100) ** 2, "time")
    return [pair(Box(max(x)), 7)[1] for x in zip(*q, strict=True)]


def cube_up(x):
    lo, hi = 0, 10**15
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid**3 * x.denominator >= x.numerator * 10**45:
            hi = mid
        else:
            lo = mid
    v = Q(hi, 10**15)
    require(v**3 >= x and (v - Q(1, 10**15)) ** 3 < x, "cube rounding")
    return v


def caps(mass, time, k):
    require(
        type(mass) in (Q, int)
        and mass > 0
        and type(time) is int
        and 0 < time <= 100000
        and type(k) in (Q, int)
        and 0 < k <= 1,
        "caps",
    )
    alpha = mass / (2 + Q(mass))
    for n in [
        48,
        52,
        56,
        60,
        64,
        72,
        80,
        88,
        96,
        112,
        128,
        160,
        192,
        224,
        256,
        320,
        384,
        512,
        768,
        1024,
        2048,
        4096,
        8192,
        16384,
        32768,
        65536,
    ]:
        u = Q(1, n)
        z = bound(u, cube_up(u * u))
        pmax = math.floor(
            2
            * time
            / (
                PI.hi
                * (
                    Box(z["thi2"] * (1 + 2 * mass * cube_up((1 - alpha) * u * u)) ** 3)
                    .sqrt()
                    .hi
                )
            )
        )
        slope2 = min(u * u, k / (alpha * z["upper"]))
        yield pmax, slope2


def count(mass, time, k):
    ranges = list(caps(mass, time, k))
    top = max(x for x, _ in ranges)
    sizes = [0] * (top + 1)
    for pmax, x in ranges:
        sizes[pmax] = max(sizes[pmax], x)
    current = 0
    N = 0
    for p in range(top, 0, -1):
        current = max(current, sizes[p])
        N += sum(math.gcd(n, p) == 1 for n in range(1, 1 + math.isqrt((p * p * current) // 1)))
    return 2 * N


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--integrate", action="store_true")
    ap.add_argument("--mass", type=Q, default=Q(1))
    ap.add_argument("--cap", type=int, default=10000)
    ap.add_argument("--thickness", type=Q, default=Q(3, 32768))
    args = ap.parse_args()
    print("Stored enclosure rows", cover(json.loads(RECORD.read_bytes())))
    if args.integrate:

        def fresh():
            for cell in CELLS:
                yield subprocess.run(
                    [HERE / "build/region", *map(str, cell)],
                    capture_output=True,
                    text=True,
                    check=True,
                ).stdout

        print("Fresh enclosure rows", cover(fresh()))
    else:
        print("Stored flow and derivative enclosures assumed.")
    for n in (48, 256, 1024, 10000, 1000000):
        u = Q(1, n)
        z = bound(u, cube_up(u * u))
        print(
            "1/" + str(n),
            "k/S",
            pair(Box(z["lower"], z["upper"]), 6),
            "T/T0",
            pair(Box(z["tlo2"], z["thi2"]).sqrt(), 6),
        )
    print(
        "Fixed inner pair, winding types at least", count(args.mass, args.cap, args.thickness)
    )


if __name__ == "__main__":
    main()
