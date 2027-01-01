"""Reconstruct the selected windows and review all 32 archived attempts."""

from __future__ import annotations

import json
from collections import Counter
from decimal import Decimal as D
from decimal import localcontext
from fractions import Fraction as Q

from refine import archive
from transfer import HERE, digest, prediction, read, require
from trial import ARMS, CAP, numerical, ordinary

PLAN = "215b687d7fae658a758acc0917caa6b82935a4f0669fb8afbc069f89ae10c2cb"


def vector(x):
    return tuple(D(x[k]) for k in ("x", "y", "T"))


def review(plan, data):
    require(data["format"] == "trisolaris.external.trials.v1", "bad collection")
    root = read(HERE / "root.json")["arithmetic"]
    origin = [sum(map(Q, root["root_box"][k])) / 2 for k in ("x", "y")]
    runs = data["runs"]
    require(len(runs) == 4, "incomplete method panel")
    result = []
    for entry, (label, arm) in zip(
        runs, ((t, a) for t in ("primary", "secondary") for a in ARMS), strict=True
    ):
        log = entry["summary"]
        target = plan[label]
        require(
            (label, arm) == (log["trial"], log["arm"])
            and log["plan"] == PLAN
            and log["budget"] == CAP,
            "changed method",
        )
        require(
            log["selected"] is None and log["status"] == "no eligible launch",
            "incorrect selection",
        )
        cost = log["cpu"]
        require(
            log["within_budget"]
            and abs(log["setup"] + log["search"] + log["refine_and_verify"] - cost) < 1e-8,
            "broken timer",
        )
        if arm == "axis":
            error = entry["initialization"]
            require(
                error["iterations"] == 0 and error["cost_cpu_s"] == 0.15,
                "missing setup failure",
            )
            cost += error["cost_cpu_s"]
        require(0 < cost < CAP, "budget exceeded")
        seeds = target["seeds"] if arm == "axis" else list(ordinary(target["q"], numerical()))
        require(len(entry["trials"]) == len(seeds) == 8, "missing launch")
        counts = Counter()
        elapsed = 0
        for i, (row, seed) in enumerate(zip(entry["trials"], seeds, strict=True)):
            require(row["seed"] == seed and row["index"] == i, "different seed order")
            require(elapsed <= row["cpu"] <= cost, "nonmonotone CPU measurements")
            elapsed = row["cpu"]
            if "unresolved" in row:
                require("z" not in row, "conflicting outcomes")
                counts[row["unresolved"]] += 1
                continue
            history = row["history"]
            require(
                vector(history[0]) == vector(seed) and len(history) <= 26,
                "invalid initial observation",
            )
            end = history[-1]
            require(
                end["profile"] == "middle"
                and D(end["residual"]) < D("1e-14")
                and vector(end) == tuple(map(D, row["z"])),
                "failed correction test",
            )
            # Even the necessary lower bound on the second component
            # fails for every nominally converged output. No word required.
            upper = 0
            for interval, value, base in zip(
                plan["inverse_chart"][1], row["z"][:2], origin, strict=True
            ):
                upper += max(map(abs, interval)) * abs(Q(value) - base) / plan["scale"]
            require(
                upper * 100 * target["scale"] < 55 * target["radius"][0]
                and row["distance"] is None,
                "failure not reproduced",
            )
            counts["converged outside window"] += 1
        result.append(dict(trial=label, arm=arm, charged_cpu=cost, counts=dict(counts)))
    return result


def check():
    with localcontext() as c:
        c.prec = 100
        plan = prediction()
        require(
            digest(HERE / "plan.json") == PLAN and plan == read(HERE / "plan.json"),
            "changed parent model",
        )
        return review(plan, archive())


if __name__ == "__main__":
    print("Stored bounds and histories assumed. No trajectory integrations.")
    print(json.dumps(check(), indent=2))
