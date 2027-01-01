"""Run all 16 fixed trial launches for a selected even q, one side per worker."""

import argparse
import hashlib
import json
import resource
import time
from decimal import Decimal as D
from decimal import getcontext
from pathlib import Path

from s2shoot import CREDIT, inspect, require, stage

PLAN = Path(__file__).resolve().parents[1] / "plan.json"
ROOT = Path(__file__).resolve().parents[3] / "verification/normal_form/roots/S2.json"


def cpu():
    c = resource.getrusage(resource.RUSAGE_CHILDREN)
    return c.ru_utime + c.ru_stime + time.process_time()


def write(p, record):
    with p.open("x") as f:
        print(json.dumps(record, default=str, indent=2), file=f)


def clock(plan):
    from fractions import Fraction as Q

    d = json.loads(ROOT.read_bytes())["arithmetic"]

    def mid(row):
        x = sum(map(Q, row)) / 2
        return D(x.numerator) / D(x.denominator)

    centre = [mid(d["root_box"][k]) for k in ("x", "y")]
    mtx = [
        [D(sum(c)) / (2 * plan["matrix_scale"]) for c in row] for row in plan["modal_matrix"]
    ]

    def assess(z, q, fr):
        x, y, t = z
        m = [sum(a * (x - xc) for a, x, xc in zip(row, (x, y), centre)) for row in mtx]
        delta = fr["invariant_period"] / q - mid(d["T_star"]) / 2
        a, b = map(abs, m)
        zone = "outside"
        if D("1e-6") < max(a, b) < D("0.0015"):
            zone = "positive" if b < a / 2 else "negative" if b > D(".54") * a else "gap"
        return dict(
            z=z,
            shift=delta,
            modes=m,
            zone=zone,
            residual=fr["residual"],
            word=fr["word"],
            same_word=fr["word"] == ("32121212121212123" * (q // 2)),
            sampled_distance=fr["sampled_distance"],
        )

    return assess


def attempt(seed, q, profile, r):
    h = r["history"]
    z = tuple(D(seed[k]) for k in ("x", "y", "T"))
    left = 32
    for kind, tol in (("float", "1e-8"), ("middle", "1e-15"), ("wide", "1e-42")):
        n = len(h)
        z = stage(z, kind, left, tol, h)
        left -= len(h) - n - 1
        if kind == profile:
            break
    return z, inspect(z, q, profile)


def main():
    getcontext().prec = 100
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("q", type=int)
    ap.add_argument("side", choices=["positive", "negative"])
    ap.add_argument("-o", "--output", required=True, type=Path)
    ap.add_argument("--profile", choices=["float", "middle", "wide"], default="middle")
    args = ap.parse_args()
    plan = json.loads(PLAN.read_bytes())
    require(
        plan["source"]["verification/normal_form/roots/S2.json"]
        == hashlib.sha256(ROOT.read_bytes()).hexdigest(),
        "root hash",
    )
    assess = clock(plan)
    target = next(v for v in plan["table"] if v["q"] == args.q)[args.side]
    args.output.mkdir()
    for i, seed in enumerate(target["seeds"]):
        start, time0 = cpu(), time.monotonic()
        rec = dict(
            credit=CREDIT,
            status="numerical_only",
            q=args.q,
            target=args.side,
            aim=target["k"],
            plan_sha=hashlib.sha256(PLAN.read_bytes()).hexdigest(),
            seed=seed,
            index=i,
            history=[],
        )
        try:
            z, fr = attempt(seed, args.q, args.profile, rec)
            rec.update(assess(z, args.q, fr))
            rec["in_cone"] = rec["zone"] == args.side
            rec["expected_shift"] = rec["shift"] * (1 if args.side == "positive" else -1) > 0
            print(
                args.q,
                args.side,
                i,
                len(rec["history"]),
                float(rec["shift"]),
                list(map(float, rec["modes"])),
                rec["zone"],
                len(rec["word"]),
                rec["same_word"],
                flush=True,
            )
        except (ValueError, ArithmeticError) as exc:
            rec.update(status="unresolved", reason=str(exc))
            print(
                args.q,
                args.side,
                i,
                len(rec["history"]),
                str(exc),
                "lastnorm",
                float(rec["history"][-1]["residual"]) if rec["history"] else None,
                flush=True,
            )
        rec.update(cpu_s=cpu() - start, wall_s=time.monotonic() - time0)
        write(args.output / (str(i) + ".json"), rec)


if __name__ == "__main__":
    main()
