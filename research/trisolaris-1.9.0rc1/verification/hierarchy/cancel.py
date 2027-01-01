"""Solve for the mass giving exactly zero total angular momentum."""

import argparse
import json
import subprocess

from region import HERE, PI, RADII, Box, Q, pair, require

# isort: split
from audit import WORKER, check_args, compare, inspect

CASES = [48, 64, 100, 256, 500, 1024, 4096, 16384, 65536, 100000]


def check(key, raw):
    p, n, _, _ = key
    t = inspect(raw, key, zero=True)
    width = t["posterior"]
    v, w, e, h = [Box(c - width, c + width) for c in t["center"]]
    b = t["bind"]
    alpha = v * e.square() / (-4 * w)
    m = 2 * alpha / (1 - alpha)
    r = Q(n, p)
    require(0 < -r <= Q(1, 48), "outside family")
    for x, c, rad in zip(
        (v, w / r, e * e * e / ((1 - alpha) * r**2), h - PI / (2 * (1 - r))),
        (1, 1, 1, 0),
        RADII,
        strict=True,
    ):
        if rad == RADII[2]:
            require((1 - rad) ** 3 < x.lo <= x.hi < (1 + rad) ** 3, "length scale")
        else:
            require((x - c).abs_upper() < rad, "branch")
    require(Q(7, 16) ** 3 * (-r) < m.lo**3 <= m.hi**3 < Q(3, 5) ** 3 * (-r), "mass bracket")
    x = [-alpha / e - Q(1, 2), -alpha / e + Q(1, 2), (1 - alpha) / e]
    vy = [-alpha * w / e - v / 2, -alpha * w / e + v / 2, (1 - alpha) * w / e]
    masses = [Box(1), Box(1), m]
    for values, expect in [(x, 0), (vy, 0), ([a * u for a, u in zip(x, vy, strict=True)], 0)]:
        require(
            sum(a * u for a, u in zip(masses, values, strict=True)).contains(expect),
            "inertial invariant",
        )
    V = sum(masses[i] * masses[j] / (x[j] - x[i]) for i, j in ((0, 1), (0, 2), (1, 2)))
    K = sum(a * u.square() for a, u in zip(masses, vy, strict=True))
    require((V - K).overlaps(b), "binding")
    return dict(
        p=p,
        n=n,
        mass=pair(m, 28),
        period=pair(t["period"], 25),
        thickness=pair(t["thickness"], 28),
        k_over_m7=pair(t["thickness"] / (m * m * m * m * m * m * m), 14),
        x=[pair(a * b, 26) for a in x],
        vy=[pair(u * (Box(2) / b).sqrt(), 26) for u in vy],
    )


def run(key):
    check_args(*key)
    require(0 < -48 * key[1] <= key[0], "ratio")
    return subprocess.run(
        [WORKER, *map(str, key), "--zero"], capture_output=True, text=True, check=True
    ).stdout


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pair", nargs=2, type=int)
    ap.add_argument("--integrate", action="store_true")
    args = ap.parse_args()
    if args.pair:
        key = (*args.pair, 80, 112)
        raw = run(key)
        print(json.dumps(dict(orbit=check(key, raw), receipt=raw), indent=2))
        return
    table = json.loads((HERE / "sample/zero.json").read_bytes())
    for p, row in zip(CASES, table, strict=True):
        key = (p, -1, 80, 112)
        raw = row["receipt"]
        orbit = check(key, raw)
        require(orbit == row["orbit"], "different launch")
        if args.integrate:
            replay = run(key)
            check(key, replay)
            compare(inspect(raw, key, zero=True), inspect(replay, key, zero=True))
        print(p, orbit["mass"][0], *orbit["k_over_m7"])
    print("Reintegrated" if args.integrate else "Stored numerical enclosures assumed.")


if __name__ == "__main__":
    main()
