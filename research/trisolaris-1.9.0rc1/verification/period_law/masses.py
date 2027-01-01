"""Integer targets for adjacent reversals. No finite validity threshold is known."""

import argparse

from comparison import ROOT
from series import require


def target(n):
    require(type(n) is int and n > 0, "positive integer required")
    # Sixth powers eliminate both radicals before taking the floor.
    value = 16 * ROOT**3 * n**12 / (2 * n + 1) ** 2
    low, high = 0, n * n
    require(high**6 > value, "contrast too large for this construction")
    while high - low > 1:
        j = (low + high) // 2
        if j**6 <= value:
            low = j
        else:
            high = j
    require(0 < low**6 <= value < (low + 1) ** 6, "rounding")
    return n * n + low, n * n - low, 2 * n * n


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("N", type=int)
    n = ap.parse_args().N
    print("Masses", *target(n))
    print(
        "Predicted sign of T_minus - T_plus for n=1 at p =",
        n,
        "positive, at",
        n + 1,
        "negative.",
    )
    print("Asymptotic targets only. This command does not validate finite trajectories.")
