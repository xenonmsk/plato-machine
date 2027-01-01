"""Continue one recorded numerical launch at the 208-bit fractional profile."""

import argparse
import time
from decimal import getcontext
from pathlib import Path

from direct import PLAN, clock, cpu, write
from review import RECORDED, as_decimal, read, validate
from s2shoot import MASSES, inspect, require, stage


def main():
    getcontext().prec = 100
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("trial", help="e.g. 14-positive-0")
    p.add_argument("-o", "--output", required=True, type=Path)
    opt = p.parse_args()
    data = read(RECORDED)
    trials = validate(data)
    q, side, i = opt.trial.split("-")
    q = int(q)
    seed, _ = trials[q, side, int(i)]
    require(seed["status"] == "numerical_only", "trial has no converged middle launch")
    assess = clock(read(PLAN))
    opt.output.mkdir()
    history = []
    start, time0 = cpu(), time.monotonic()
    # Retain the slightly stricter historical bound. The two earlier stage
    # terminal observations are counted against the 32-correction budget here.
    z = stage(as_decimal(seed["z"]), "wide", 32 - len(seed["history"]), "1e-42", history)
    launch = dict(x=str(z[0]), y=str(z[1]), T=str(z[2]), masses=list(MASSES), G=1)
    write(opt.output / "launch.json", launch)
    fr = inspect(z, q, "wide")
    summary = assess(z, q, fr)
    write(
        opt.output / "diag.json",
        dict(
            flight=fr,
            history=history,
            summary=summary,
            wall=time.monotonic() - time0,
            cpu=cpu() - start,
        ),
    )
    print(
        "Numerical only", opt.trial, "residual", summary["residual"], "shift", summary["shift"]
    )


if __name__ == "__main__":
    main()
