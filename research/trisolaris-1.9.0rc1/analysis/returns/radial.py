"""A separate exploration along linear-mode rays. No trajectory is an inclusion."""

import argparse
import json
import sys
from decimal import Decimal as D
from decimal import getcontext
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "numerical"))
from direct import PLAN, ROOT, clock, cpu  # noqa: E402
from s2shoot import binding, inspect, residual, stage, trial  # noqa: E402


def midpoint(z):
    return float(sum(map(Q, z)) / 2)


def sample(q, stride, offset, folder, limit):
    getcontext().prec = 85
    p = json.loads(PLAN.read_bytes())
    source = json.loads(ROOT.read_bytes())["arithmetic"]
    xyz = np.array([midpoint(source["root_box"][k]) for k in ("x", "y")])
    parent = midpoint(source["T_star"])
    mat = np.linalg.inv(
        np.array(p["modal_matrix"], dtype=float).mean(axis=2) / p["matrix_scale"]
    )
    assess = clock(p)
    start = cpu()
    sequence = [
        (sign * r, r * skew / 100)
        for r in range(60, 481, 20)
        for sign in (-1, 1)
        for skew in (0, 25, -25, 40, -40, 10, -10)
    ]
    rng = np.random.default_rng(37)
    rng.shuffle(sequence)
    with (folder / f"scan-{q}-{offset}.jsonl").open("x", buffering=1) as fh:
        for index, (a, b) in enumerate(sequence):
            if index % stride != offset:
                continue
            if cpu() - start > limit:
                break
            t = cpu()
            x, y = xyz + mat @ np.array([a, b]) * 1e-6
            en = binding(D(str(x)), D(str(y)))
            z = (D(str(x)), D(str(y)), D(q) * D(str(parent)) / (2 * en * en.sqrt()))
            rec = dict(q=q, index=index, ray=[a, b], start=z)
            history = []
            try:
                first = trial(*z, profile="float", gradient=False)
                err = float(residual(first))
                rec["initial_residual"] = err
                if err > 0.025:
                    raise ValueError("screen")
                m = stage(z, "float", 16, "3e-9", history)
                summary = assess(m, q, inspect(m, q, "float"))
                rec.update(summary)
                if (
                    summary["zone"] == "positive"
                    and summary["same_word"]
                    and summary["shift"] > D("1e-12")
                ):
                    print(q, index, summary["shift"], summary["modes"], flush=True)
                    m = stage(m, "middle", 5, "1e-14", history)
                    rec.update(assess(m, q, inspect(m, q, "middle")))
                    (folder / f"{q}-{index}.json").write_text(
                        json.dumps(rec, default=str, indent=2) + "\n"
                    )
            except (ArithmeticError, ValueError) as ex:
                rec["reason"] = str(ex)
            rec.update(cpu=cpu() - t, iterations=len(history))
            print(json.dumps(rec, default=str), file=fh)
    print("finished", q, offset, cpu() - start)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("q", type=int)
    ap.add_argument("--offset", type=int, default=0)
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--budget", type=int, default=100)
    ap.add_argument("-o", type=Path, required=True)
    args = ap.parse_args()
    args.o.mkdir(exist_ok=True)
    sample(args.q, args.stride, args.offset, args.o, args.budget)
