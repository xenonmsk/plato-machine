"""Score all orders on the second, independently frozen test set."""

import argparse
import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
from study import (  # noqa: E402
    LEVELS,
    Box,
    absolute,
    forecast,
    inputs,
    magnitude,
    orbit,
    plan,
    require,
    sign,
    validate,
)

PIN = "11fd6a0e5325c0217745da1e46ad56cf517483b7799465c05405136617b7b3be"


def shape(spec):
    a, b, c, *_ = spec
    return tuple(sorted(Q(x, a + b + c) for x in (a, b, c)))


def targets():
    raw = (ROOT / "plan.json").read_bytes()
    require(hashlib.sha256(raw).hexdigest() == PIN, "second plan differs")
    data = json.loads(raw)
    require(data["orders"] == LEVELS and len(data["cases"]) == 4, "test dimensions")
    earlier = {shape(inputs(row)) for row in plan()}
    earlier.update(shape(x) for x in ((1, 2, 3), (5, 1, 10)))
    for row in data["cases"]:
        key = inputs(row)
        a, b, c, p, n = key
        require(shape(key) not in earlier and p < 57 * n, "mass copy or old search band")
        earlier.add(shape(key))
        signs = [sign(Box(*map(Q, z))) for z in row["forecasts"]]
        require(
            signs[-1] == row["predicted_sign"]
            and signs[-1] * signs[LEVELS.index(row["opposed_order"])] == -1,
            "missing disagreement",
        )
    return data["cases"]


def verify(rows, derive=False, integrate=False, fast=False):
    require(len(rows) == 8, "incomplete ledger")
    results = []
    for i, case in enumerate(targets()):
        models = case["forecasts"]
        if derive:
            require(forecast(case, 18, fast) == models, "changed predictions")
        data = rows[2 * i : 2 * i + 2]
        if integrate:
            pair = []
            for previous in data:
                key = tuple(previous["inputs"])
                fresh = orbit.record(key)
                orbit.same(key, previous, fresh)
                pair.append(fresh)
            data = pair
        observed = validate(case, data, models, registered=False)
        for score in observed.get("scores", []):
            score["stage"] = "prospective"
        if observed["status"] == "resolved":
            a, b, c, p, n = inputs(case)
            gap, _ = magnitude(
                case,
                *(
                    orbit.inspect(r["raw"], (a, b, c, p, w, 80, 70))
                    for r, w in zip(data, (n, -n), strict=True)
                ),
            )
            errors = [absolute(Box(*map(Q, u)) - gap) for u in models]
            observed["tests"] = dict(
                correct_sign=observed["direction"] == case["predicted_sign"],
                beats_ten=errors[-1].hi < errors[4].lo,
                under_ten_percent=10 * errors[-1].hi < gap.abs_lower(),
            )
        results.append(observed)
    summary = {
        k: sum(int(z.get("tests", {}).get(k, False)) for z in results)
        for k in ("correct_sign", "beats_ten", "under_ten_percent")
    }
    return dict(plan_sha256=PIN, pairs=4, summary=summary, cases=results)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--derive", action="store_true")
    p.add_argument("--fast", action="store_true")
    p.add_argument("--integrate", action="store_true")
    opts = p.parse_args()
    data = json.loads((ROOT / "receipts.json").read_bytes())
    report = verify(data, opts.derive, opts.integrate, opts.fast)
    if not opts.integrate:
        require(report == json.loads((ROOT / "results.json").read_bytes()), "different score")
    print("Fresh interval integrations." if opts.integrate else "Stored trajectories assumed.")
    print("Recomputed formal series." if opts.derive else "Frozen predictions used.")
    print(report["summary"], "out of four")
    for item in report["cases"]:
        print(
            *item["abc_p_n"],
            item["status"],
            item.get("direction"),
            [t["relative_error"][1] for t in item.get("scores", []) if t["order"] in (10, 18)],
        )
