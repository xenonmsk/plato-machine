"""Run one registered S2 arm. No signed shift is used in selecting a candidate."""

import argparse
import json
import sys
import time
from decimal import Decimal as D
from decimal import getcontext
from pathlib import Path

from rule import ARMS, CAP, HERE, ROOT, TARGETS, coefficients, forecast, require

sys.path[:0] = [str(ROOT / "verification/return_proof"), str(HERE.parent / "returns/numerical")]
import proof  # noqa: E402
from direct import PLAN, attempt, clock, cpu, write  # noqa: E402
from s2shoot import MASSES, stage  # noqa: E402


def proposed(cell):
    q = cell["q"]
    mode = next(spec for spec in TARGETS if spec[0] == q)
    require(forecast(coefficients(), *mode) == cell, "changed forecast")
    return clock(json.loads(PLAN.read_bytes()))


def priority(rec, cell):
    if "z" not in rec or not rec["same_word"]:
        return None
    a, b = map(lambda u: abs(D(u)), rec["modes"])
    if not (D("1e-6") < max(a, b) < D(".0015")):
        return None
    if cell["mode"] == 2:
        a, b = b, a
    r = D(sum(cell["radius"])) / (2 * cell["scale"])
    return (a - r) ** 2 + b * b, rec["index"]


def run(q, arm, out):
    getcontext().prec = 100
    out.mkdir()
    cell = next(
        r for r in json.loads((HERE / "plan.json").read_bytes())["cases"] if r["q"] == q
    )
    t0, c0 = time.monotonic(), cpu()
    assess = proposed(cell)
    setup = cpu() - c0
    rows = []
    for index, seed in enumerate(cell[arm]):
        if cpu() - c0 >= CAP:
            break
        rec = dict(index=index, seed=seed, history=[])
        try:
            marks = q * cell["chi"]
            z, fr = attempt(seed, marks, "middle", rec)
            rec.update(assess(z, marks, fr))
        except (ValueError, ArithmeticError) as exc:
            rec["reason"] = str(exc)
        rec["cpu"] = cpu() - c0
        rows.append(rec)
        write(out / f"{index}.json", rec)
    search = cpu() - c0 - setup
    scores = [v for r in rows if (v := priority(r, cell)) is not None]
    picked = None
    status = "no eligible correction"
    refined = 0
    inclusion = 0
    if scores and cpu() - c0 < CAP:
        picked = min(scores)[1]
        beg = cpu()
        trace = []
        try:
            z = stage(rows[picked]["z"], "wide", 8, "1e-42", trace)
            launch = out / "launch.json"
            write(launch, dict(x=str(z[0]), y=str(z[1]), T=str(z[2]), masses=list(MASSES), G=1))
            status = "over budget"
            refined = cpu() - beg
            if cpu() - c0 < CAP:
                status = "inconclusive"
                result = proof.prove(launch, "exact", 148, 0, "all")
                write(out / "proof.json", result)
                status = "included"
        except (ArithmeticError, ValueError) as exc:
            status = str(exc)
        if not refined:
            refined = cpu() - beg
        inclusion = cpu() - beg - refined
        write(out / "trace.json", trace)
    used = cpu() - c0
    report = dict(
        q=q,
        arm=arm,
        selected=picked,
        budget=CAP,
        setup=setup,
        search=search,
        refinement=refined,
        inclusion=inclusion,
        cpu=used,
        eligible=used <= CAP,
        status=status,
        wall=time.monotonic() - t0,
    )
    write(out / "log.json", report)
    print(report, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=int, choices=[t[0] for t in TARGETS])
    parser.add_argument("arm", choices=ARMS)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    run(args.q, args.arm, args.out)
