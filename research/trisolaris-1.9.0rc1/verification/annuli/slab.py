"""Check a uniform contraction over a signed winding interval and identify examples."""

from __future__ import annotations

import argparse
import json
import math
import subprocess
from fractions import Fraction as Q

from audit import HERE, PI, Box, inspect, multiply, pair, profiles, require, witness

EXP = 8
CUTS = 48
RADII = [Q(1, 8192), Q(1, 32), Q(1, 32), Q(1, 2048)]
SAMPLE = HERE / "sample"


def radial_bound():
    """Rational constants for the two Neumann endpoints in uniform.md."""
    lo, hi = Q(979, 1000), Q(1021, 1000)
    eps = Q(23, 1024) * (1 + RADII[2])
    g = Q(2, 3) * (1 + RADII[2]) ** 3
    eta, H = Q(1, 100), Q(158, 100)
    offset = PI.hi / (2 * 255) + RADII[3]
    require(offset < eta and PI.hi / 2 + offset < H, "quarter length")
    K = 1 + 4 * eta**2 / (1 - eta**2 / 2)
    require(K < Q(1001, 1000), "Green kernel")
    A = g * hi / lo**3
    D = hi * A
    L = 1 + RADII[0] + H * D / 256**2
    alpha = max(1 / lo**3 - 1, 1 - 1 / hi**3)
    require(K * alpha < 1, "radial inversion")
    Z = K * (A + D * H * L / lo**3) / (1 - K * alpha)
    M = 3 * g / (2 * lo**2)
    osc = 2 * Z / lo**2 + eps * M * H**2 / lo**2 + g * hi**2 / lo**3
    require(Z < Q(232, 100) and hi * osc < Q(584, 100), "radial oscillation")
    return hi * osc


def caps():
    # These are consequences of universal trajectory bounds, not fits
    # to the sampled point-like roots. The mean potential is 2B.
    low, high = Q(979, 1000), Q(1021, 1000)
    require(high / low - 1 < Q(43, 1000), "thickness")
    upper_eps = Q(23, 1024) * (1 + RADII[2])
    min_u, max_u = 1 / high, (1 + 2 * upper_eps) / low
    err = 2 * (1 + Q(1, 256)) * RADII[3] / PI.lo
    require((1 - err) ** 2 * min_u**3 > Q(96, 100) ** 2, "physical period lower")
    require((1 + err) ** 2 * max_u**3 < Q(111, 100) ** 2, "physical period upper")
    require(radial_bound() < 6, "uniform quadratic bound")
    return Q(6, 256**2), Q(111, 100)


def count(limit, thickness=None):
    require(type(limit) is int and 0 < limit <= 100000, "time cap out of range")
    k, c = caps()
    pmax = math.floor((2 * limit) / (c * PI.hi))
    if thickness is not None:
        require(
            type(thickness) in (Q, int) and 0 < thickness <= 1,
            "positive rational thickness required",
        )
        k = min(k, thickness)
    # For fixed n, admissible p run from ceil(n sqrt(6/k)) to pmax.
    pairs = 0
    for n in range(1, pmax // 256 + 1):
        bound = 6 * n * n / k
        if bound > pmax**2:
            break
        first = math.isqrt(math.ceil(bound) - 1) + 1
        require((first - 1) ** 2 < bound <= first**2 and first >= 256 * n, "bad lower endpoint")
        pairs += sum(math.gcd(p, n) == 1 for p in range(first, pmax + 1))
    return dict(
        energy=-1,
        thickness=str(k),
        period=limit,
        pmax=pmax,
        positive_pairs=pairs,
        labelled_classes=6 * pairs,
        modulo_permutation=2 * pairs,
    )


def verify(raw):
    header, *lines, stop = raw.splitlines()
    require(header == f"slab 1 {EXP} {CUTS}" and stop == "success", "slab header")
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
    require(Q(2, 3) * Q(1, 2**EXP) ** 2 < Q(23, 1024) ** 3, "uncovered curve")
    # B>0 follows from the initial pair potential >=1 and this kinetic bound.
    kinetic = (1 + RADII[0]) ** 2 / 2 + Q(23, 1024) * (1 + RADII[1]) ** 2 / (1 - RADII[2]) ** 2
    require(kinetic < 1, "unresolved energy")
    require(
        data["clear"].lo > Q(979, 1000) and data["large"].hi < Q(1021, 1000), "radial bounds"
    )
    caps()
    return ratios


def link(p, n, t):
    r = Q(n, p)
    require(0 < abs(r) <= Q(1, 2**EXP), "outside interval")
    v, w, e, h = [Box(c - t["radius"], c + t["radius"]) for c in t["center"]]
    require((v - 1).abs_upper() < RADII[0], "inner velocity")
    require((w / r - 1).abs_upper() < RADII[1], "outer velocity")
    cube = Q(2, 3) * r * r
    require(
        (1 - RADII[2]) ** 3 * cube < e.lo**3 <= e.hi**3 < (1 + RADII[2]) ** 3 * cube,
        "length scale",
    )
    require((h - PI / (2 * (1 - r))).abs_upper() < RADII[3], "flight clock")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--integrate", action="store_true")
    cli.add_argument("--cap", type=int, default=10000)
    cli.add_argument(
        "--thickness", type=Q, help="positive rational or decimal upper bound on k"
    )
    arg = cli.parse_args()
    raw = (SAMPLE / "slab.txt").read_text()
    ratios = verify(raw)
    if arg.integrate:
        run = subprocess.run(
            [HERE / "build/family", str(EXP), str(CUTS)],
            text=True,
            capture_output=True,
            check=True,
        )
        ratios = verify(run.stdout)
    rows = json.loads((SAMPLE / "receipts.json").read_bytes())
    total = 0
    for (group, key), obj in zip(profiles(), rows, strict=True):
        p, n, _, _ = key
        require(obj == witness(group, key, obj["raw"]), "witness mismatch")
        if group == "series" and abs(n) * 2**EXP <= p:
            link(p, n, inspect(obj["raw"], key))
            total += 1
    print(count(arg.cap, arg.thickness))
    print("Normalized row bounds:", [pair(Box(r), 7)[1] for r in ratios])
    print("Local branch identified for", total, "sampled solutions with 0 < |n/p| <= 1/256.")
    print(
        "Fresh slab" if arg.integrate else "Stored slab bounds assumed.",
        "Stored individual flights assumed.",
    )


if __name__ == "__main__":
    main()
