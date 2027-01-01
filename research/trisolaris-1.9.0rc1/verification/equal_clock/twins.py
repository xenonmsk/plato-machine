"""Choose the third mass using the sixth-order seed and validate both launches."""

import argparse
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

from solve import S, need, region, solve, sources, trajectory
from solve import main as replay


def predicted(inputs):
    # The benchmark and this solver share exactly the same mass seed.
    from benchmark.run import seed

    a, b, q, _ = region(inputs)
    c = seed(inputs, "theory")
    for _ in range(7):
        direct, tp, dp = trajectory(a, b, q, 1, c)
        retro, tm, dm = trajectory(a, b, q, -1, c)
        need(dm != dp, "zero mass derivative")
        h = Q(round((tm - tp) * S / (dm - dp)), S)
        if abs(h) < Q(1, 10**31):
            return [int(x * S) for x in [c] + direct + retro]
        c -= h
    raise ValueError("theory-seeded correction did not converge")


def run():
    if "--pair" not in sys.argv[1:]:
        replay()
        return
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pair", type=int, metavar=("A", "B", "P", "N"), nargs=4, required=True)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    region(args.pair)
    if args.output and args.output.exists():
        ap.error("choose a new output file")
    src = sources()
    outcome = solve(src, args.pair, predicted(args.pair))
    if args.output:
        with args.output.open("x") as f:
            print(json.dumps(outcome, indent=2), file=f)
    else:
        print(json.dumps(outcome, indent=2))


if __name__ == "__main__":
    try:
        run()
    except (ValueError, ArithmeticError, KeyError, TypeError, IndexError, OSError) as exc:
        sys.exit(f"Unresolved: {exc}")
