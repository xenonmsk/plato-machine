"""Single-worker held-out comparison. Each arm has its own process CPU clock."""

import argparse
import json
import math
import sys
import time
from decimal import Decimal as D
from decimal import getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
for d in (HERE / "numerical", HERE.parents[1] / "verification" / "return_proof"):
    sys.path.insert(0, str(d))
import proof  # noqa: E402
from axis import prediction  # noqa: E402
from direct import PLAN, ROOT, attempt, clock, cpu, write  # noqa: E402
from forecast import forecast  # noqa: E402
from s2shoot import MASSES, binding, stage  # noqa: E402

BUDGET = 92
ARMS = ("ordinary", "two-mode", "axis")


def proposals(arm):
    parent = json.loads(ROOT.read_bytes())["arithmetic"]
    q = 12
    if arm == "ordinary":
        from fractions import Fraction

        def mid(s):
            return float(sum(map(Fraction, s)) / 2)

        x0, y0 = [mid(parent["root_box"][k]) for k in ("x", "y")]
        p = q * mid(parent["T_star"]) / 2
        for i in range(8):
            a = math.pi * (i + 0.5) / 4
            x, y = [D(str(w)) for w in (x0 + 5e-5 * math.cos(a), y0 + 5e-5 * math.sin(a))]
            e = binding(x, y)
            yield dict(x=str(x), y=str(y), T=str(D(str(p)) / (e * e.sqrt())))
    elif arm == "two-mode":
        m = forecast()
        assert m == json.loads(PLAN.read_bytes())
        yield from next(r for r in m["table"] if r["q"] == q)["negative"]["seeds"]
    elif arm == "axis":
        m = prediction()
        assert m == json.loads((HERE / "axis-plan.json").read_bytes())
        yield from m["seeds"]


def run(arm, out):
    getcontext().prec = 100
    out.mkdir()
    start = cpu()
    t = time.monotonic()
    inputs = list(proposals(arm))
    classify = clock(json.loads(PLAN.read_bytes()))
    setup = cpu() - start
    selected = None
    for i, seed in enumerate(inputs):
        if cpu() - start >= BUDGET:
            break
        h = dict(index=i, seed=seed, history=[])
        try:
            z, f = attempt(seed, 12, "middle", h)
            outcome = classify(z, 12, f)
            h.update(outcome)
            # Select without looking at the period shift or the second brake.
            if (
                selected is None
                and outcome["zone"] not in ("outside", "gap")
                and outcome["same_word"]
            ):
                selected = (i, z)
        except (ArithmeticError, ValueError) as e:
            h["reason"] = str(e)
        h["finish_cpu"] = cpu() - start
        write(out / f"{i}.json", h)
    search = cpu() - start - setup
    status = "no eligible corrected candidate"
    picked = None
    try:
        if selected is not None and cpu() - start < BUDGET:
            picked, z = selected
            trace = []
            z = stage(z, "wide", 8, "1e-42", trace)
            write(out / "trace.json", trace)
            launch = out / "launch.json"
            write(launch, dict(x=str(z[0]), y=str(z[1]), T=str(z[2]), masses=list(MASSES), G=1))
            status = "budget exhausted"
            if cpu() - start < BUDGET:
                result = proof.prove(launch, "exact", 148, 0, "all")
                write(out / "proof.json", result)
                status = "included"
    except (ArithmeticError, ValueError) as e:
        status = str(e)
    elapsed = cpu() - start
    summary = dict(
        arm=arm,
        budget=BUDGET,
        selected=picked,
        status=status,
        setup=setup,
        search=search,
        refine_and_check=elapsed - setup - search,
        cpu=elapsed,
        eligible=elapsed <= BUDGET,
        wall=time.monotonic() - t,
    )
    write(out / "log.json", summary)
    print(summary, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("arm", choices=ARMS)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    run(args.arm, args.out)
