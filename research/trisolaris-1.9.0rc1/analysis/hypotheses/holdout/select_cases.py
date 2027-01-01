"""Repeat the two-pass, theory-only selection without reading any orbit."""

import argparse
import json
from fractions import Fraction as Q

from verify import ROOT, forecast, require, targets


def candidate(masses, offset):
    a, b, c = masses
    M = a + b
    y0 = (1552 / 225) ** 1.5 * (M / (a - b)) ** 3 * (M + c) / M
    beta = c / (M + c)
    f = (1 - beta) ** (1 / 3)

    def value(q):
        z = (f * (a - b) / M * q ** (1 / 3)) ** 2
        g4 = (171 / beta - 132) / 256 - 675 / 2048 * z
        g6 = (
            2507 / 72
            - 325 / 48 * beta
            + z
            * (-171 / 256 / beta + 34917 / 4096 + 3615 / 1024 * beta - 18225 / 1024 * beta**2)
            - 2475 / 2048 * z * z
        )
        return 97 / 16 - 225 / 256 * z + g4 * f * f / q ** (4 / 3) + g6 / q**2

    lo = y0 * 0.93
    hi = y0 * 1.07
    require(value(lo) + offset > 0 > value(hi) + offset, "no bracket")
    for _ in range(55):
        md = (lo + hi) / 2
        if value(md) + offset > 0:
            lo = md
        else:
            hi = md
    x = Q(lo).limit_denominator(int(96000 / hi))
    return [a, b, c, x.numerator, x.denominator]


def select(derive=False, fast=False):
    seeds = json.loads((ROOT / "seeds.json").read_bytes())
    selected = []
    for j, ((key, previous), case) in enumerate(zip(seeds, targets(), strict=True)):
        masses = key[:3]
        require(candidate(masses, 0) == key, "changed seed")
        if derive:
            require(forecast(dict(abc_p_n=key), 18, fast) == previous, "different seed law")
        if j == 2:
            chosen = key
        else:
            lower = [5, 4, None, 7][j]
            offset = 0.5 * (float(previous[lower][0]) + float(previous[-1][0])) - float(
                previous[2][0]
            )
            chosen = candidate(masses, offset)
        require(chosen == case["abc_p_n"], "different final candidate")
        selected.append(chosen)
    return selected


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--derive", action="store_true")
    p.add_argument("--fast", action="store_true")
    opts = p.parse_args()
    print("Fresh seed series." if opts.derive else "Stored seed series assumed.")
    for case in select(opts.derive, opts.fast):
        print(*case)
