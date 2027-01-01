"""Compare prospective period-order forecasts with validated half-turns."""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

from design import ranking
from jet import HERE, cube, jet, require

# isort: split
import orbit
from orbit import Box, pair

FROZEN = "0aeb90d4c8b412c3ac332e29f949e3c9815c17fbb67c40512976e774980f5324"
LEVELS = [0, 4, 6, 8, 10, 12, 14, 16, 18]
TAGS = ["C-57/238", "C+7/10", "C-1/3", "C+3/5", "B-1/10", "B+57/238", "A+1/10", "A-1/3"]


def inputs(case):
    a, b, c, p, n = case["abc_p_n"]
    require(
        all(type(i) is int and 1 <= i <= 10000 for i in (a, b, c)) and a != b,
        "unequal positive inner masses",
    )
    orbit.check_args(p, n, 80, 70)
    require(n > 0, "positive outer winding required")
    return a, b, c, p, n


def forecast(case, through=10, fast=False):
    terms = jet(*inputs(case), through=through, fast=fast)
    return [pair(sum(terms[:i]), 20) for i in range(1, len(terms) + 1)]


def plan():
    content = (HERE / "plan.json").read_bytes()
    require(hashlib.sha256(content).hexdigest() == FROZEN, "different prospective plan")
    items = json.loads(content)
    require(
        items["terms"] == LEVELS[:5] and [c["slot"] for c in items["cases"]] == TAGS,
        "registration",
    )
    return items["cases"]


def sign(x):
    return 1 if x.lo > 0 else -1 if x.hi < 0 else 0


def absolute(x):
    return Box(x.abs_lower(), x.abs_upper())


def cb(x):
    return Box(cube(x.lo).lo, cube(x.hi).hi)


def magnitude(case, s, t):
    """Reconstruct the mean action difference from two normalizations."""
    a, b, c, p, n = inputs(case)
    M = a + b
    beta = Q(c, M + c)
    scale = orbit.PI * p * a * b * Box(Q(a * b, 2 * M)).sqrt()
    wt = Q(p, n) ** 5 / beta**2

    def direct(z, w):
        return (
            z["bind"] * 3 / (a * b) * cb((z["launch"][3] * (p - w) / (orbit.PI * p)).square())
        )

    g = wt * (direct(t, -n) - direct(s, n))
    u, v = cb(t["T"] / scale), cb(s["T"] / scale)
    dt = t["T"] - s["T"]
    r = Q(3, 2) * wt * (dt / scale) * (u + v) / (u.square() + u * v + v.square())
    gap = orbit.intersection(g, r)
    if sign(dt) == 0 or sign(gap) == 0:
        return None, dt
    require(sign(gap) == sign(dt), "action and period signs disagree")
    return gap, dt


def grade(predictions, observed, registered=True):
    require(sign(observed) != 0, "unresolved observation")
    boxes = [Box(*map(Q, r)) for r in predictions]
    require(len(boxes) in (5, 9), "wrong sequence")
    errors = [absolute(t - observed) for t in boxes]
    score = []
    for i, err in enumerate(errors):
        performance = (
            "base"
            if i == 2
            else "better"
            if err.hi < errors[2].lo
            else "worse"
            if err.lo > errors[2].hi
            else "overlap"
        )
        score.append(
            dict(
                order=LEVELS[i],
                stage=("prospective" if i < 5 else "retrospective")
                if registered
                else "new trial",
                sign=sign(boxes[i]),
                hit=sign(boxes[i]) == sign(observed),
                relative_error=pair(err / absolute(observed), 12),
                against_six=performance,
            )
        )
    return score


def validate(case, records, forecasts, registered=True):
    a, b, c, p, n = inputs(case)
    proof = []
    launches = []
    for w, row in zip((n, -n), records, strict=True):
        key = (a, b, c, p, w, 80, 70)
        require(row == orbit.witness("half", key, row["raw"]), "different witness")
        z = orbit.inspect(row["raw"], key)
        launches.append(orbit.initial(key, z))
        proof.append(z)
    gap, dt = magnitude(case, *proof)
    result = dict(abc_p_n=list(inputs(case)), launches=launches, T_minus_T_plus=pair(dt, 36))
    if gap is None:
        return dict(**result, status="unresolved")
    return dict(
        **result,
        status="resolved",
        observed=pair(gap, 20),
        direction=sign(gap),
        scores=grade(forecasts, gap, registered),
    )


def study(records, derive=False, fresh=False, fast=False):
    cases = plan()
    extension = json.loads((HERE / "extension.json").read_bytes())
    require(len(records) == len(cases) * 2, "missing half-flight")
    rows = []
    for i, (case, extra) in enumerate(zip(cases, extension, strict=True)):
        root = records[2 * i : 2 * i + 2]
        predictions = case["forecasts"] + extra
        if derive:
            require(forecast(case, 18, fast) == predictions, "formal replay mismatch")
        result = validate(case, root, predictions)
        if fresh:
            flights = []
            for original in root:
                key = tuple(original["inputs"])
                repeated = orbit.record(key)
                orbit.same(key, original, repeated)
                flights.append(repeated)
            result = validate(case, flights, predictions)
        rows.append(result)
    summary = []
    for i, level in enumerate(LEVELS):
        scores = [r["scores"][i] for r in rows if r["status"] == "resolved"]
        summary.append(
            dict(
                order=level,
                sign_hits=sum(q["hit"] for q in scores),
                strictly_better_than_six=sum(q["against_six"] == "better" for q in scores),
                unresolved=len(cases) - len(scores),
                total=len(cases),
            )
        )
    return dict(plan_sha256=FROZEN, summary=summary, cases=rows)


def repeat(rows, fresh=False):
    recorded = json.loads((HERE / "repeat.json").read_bytes())
    roots = []
    case = plan()[0]
    a, b, c, p, n = inputs(case)
    for k, row, old in zip((n, -n), recorded, rows[:2], strict=True):
        key = (a, b, c, p, k, 112, 76)
        require(row == orbit.witness("half", key, row["raw"]), "repeat inputs")
        if fresh:
            rec = orbit.record(key)
            orbit.same(key, row, rec)
            row = rec
        t = orbit.inspect(old["raw"], (a, b, c, p, k, 80, 70))
        z = orbit.inspect(row["raw"], key)
        require(
            all(
                abs(x - y) + z["posterior"] < t["radius"]
                for x, y in zip(t["center"], z["center"], strict=True)
            ),
            "different root",
        )
        for name in ("T", "bind", "k"):
            require(t[name].overlaps(z[name]), "repeat mismatch")
        roots.append(z)
    val, dt = magnitude(case, *roots)
    require(val is not None and sign(val) == 1, "repeat sign")
    forecasts = case["forecasts"] + json.loads((HERE / "extension.json").read_bytes())[0]
    return dict(T_gap=pair(dt, 36), observed=pair(val, 20), scores=grade(forecasts, val))


def save(path, obj):
    with path.open("x") as fp:
        print(json.dumps(obj, indent=2), file=fp)


def launch_trial(spec, fast, target=None):
    case = dict(abc_p_n=list(spec))
    predictions = forecast(case, 18, fast)
    model = dict(**case, orders=LEVELS, scaled_gaps=predictions, certified_orbit=False)
    if target is None:
        return model
    target.mkdir()
    save(target / "forecast.json", model)
    a, b, c, p, n = inputs(case)
    rows = []
    for k in (n, -n):
        key = (a, b, c, p, k, 80, 70)
        try:
            row = orbit.record(key)
        except (OSError, ValueError) as exc:
            row = dict(inputs=key, unresolved=str(exc)[:300])
        save(target / ("positive.json" if k > 0 else "negative.json"), row)
        rows.append(row)
    if any("unresolved" in row for row in rows):
        result = dict(status="unresolved")
    else:
        result = validate(case, rows, predictions, registered=False)
    save(target / "result.json", result)
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument(
        "--design",
        action="store_true",
        help="list the highest ranked candidates in each heuristic category",
    )
    for name in ("predict", "trial"):
        mode.add_argument("--" + name, type=int, nargs=5, metavar=("A", "B", "C", "P", "N"))
    cli.add_argument(
        "--range",
        type=int,
        nargs=2,
        metavar=("MIN", "MAX"),
        help="leading critical inverse slope range",
    )
    cli.add_argument("--output", type=Path, help="new directory required for --trial")
    cli.add_argument("--derive", action="store_true", help="recompute all formal predictions")
    cli.add_argument(
        "--integrate",
        action="store_true",
        help="reintegrate all registered motions and the repeat",
    )
    cli.add_argument(
        "--fast", action="store_true", help="use python-flint rationals for formal algebra"
    )
    arg = cli.parse_args()
    if bool(arg.output) != bool(arg.trial):
        cli.error("--trial requires --output and conversely")
    if arg.range and not arg.design:
        cli.error("--range requires --design")
    if (arg.design or arg.trial or arg.predict) and (arg.integrate or arg.derive):
        cli.error("select a single activity")
    if arg.design:
        selected = ranking(*(arg.range or []))
        for slot, c in sorted(selected.items()):
            print(
                slot,
                *c[4:9],
                "G0 G4 G6",
                *(f"{v:.6g}" for v in (c[1], c[2], c[3] * c[-2] ** (-8 / 3))),
            )
        return
    if arg.trial or arg.predict:
        out = launch_trial(arg.trial or arg.predict, arg.fast, arg.output)
        print(json.dumps(out, indent=2))
        return
    rows = json.loads((HERE / "receipts.json").read_bytes())
    result = study(rows, arg.derive, arg.integrate, arg.fast)
    if not arg.integrate:
        require(
            result == json.loads((HERE / "results.json").read_bytes()), "stored score mismatch"
        )
    ctrl = repeat(rows, arg.integrate)
    print(
        "Fresh interval integrations."
        if arg.integrate
        else "Stored trajectory enclosures assumed."
    )
    print("Fresh formula calculation." if arg.derive else "Stored formal predictions assumed.")
    for a in result["summary"]:
        print(
            "order",
            a["order"],
            "signs",
            a["sign_hits"],
            "/",
            a["total"],
            "improved on order six",
            a["strictly_better_than_six"],
            "unresolved",
            a["unresolved"],
            "prospective" if a["order"] <= 10 else "retrospective",
        )
    print("First pair on second mesh, observed scaled gap", *ctrl["observed"])


if __name__ == "__main__":
    main()
