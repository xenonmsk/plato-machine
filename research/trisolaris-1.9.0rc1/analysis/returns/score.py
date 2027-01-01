"""Audit the prospectively frozen single-mode comparison. Stored bounds assumed."""

import hashlib
import json
from decimal import getcontext
from fractions import Fraction as Q
from pathlib import Path

from axis import prediction, score
from holdout import ARMS, BUDGET, clock, proposals
from numerical.review import check_summary, coordinates, history
from phase import phase_test
from verify import (
    I,
    as_box,
    compare_flights,
    events,
    match,
    packed,
    physical,
    read,
    require,
    source_check,
    validate_word,
)

HERE = Path(__file__).resolve().parent
DATA = HERE / "holdout"
PIN = "c05e34dfe99703ce7f2a8694ab7c90dc4ed96365f14bc09f3c25d8ccaf8b1e82"


def audit_trials(arm, plan):
    log = read(DATA / arm / "log.json")
    require(
        log["arm"] == arm and log["status"] == "included" and log["eligible"] is True,
        "unverified selection",
    )
    require(log["budget"] == BUDGET == 92 and 0 < log["cpu"] <= BUDGET, "CPU cap")
    require(
        abs(sum(log[k] for k in ("setup", "search", "refine_and_check")) - log["cpu"]) < 1e-6,
        "timing mismatch",
    )
    starts = list(proposals(arm))
    require(len(starts) == 8, "seed count")
    last = log["setup"]
    passing = []
    scores = clock(plan)
    for i, seed in enumerate(starts):
        row = read(DATA / arm / f"{i}.json")
        require(
            row["index"] == i
            and row["seed"] == seed
            and last <= row["finish_cpu"] <= log["cpu"],
            "changed trial",
        )
        last = row["finish_cpu"]
        ok = "reason" not in row
        history(row["history"], coordinates(seed), ["float", "middle"], ok)
        if ok:
            z = coordinates(row["history"][-1])
            check_summary(row, scores, z, 12)
            if row["zone"] not in ("outside", "gap") and row["same_word"]:
                passing.append((i, z))
    require(passing and passing[0][0] == log["selected"], "selection changed")
    trace = read(DATA / arm / "trace.json")
    history(trace, passing[0][1], ["wide"], True)
    require(
        coordinates(trace[-1]) == coordinates(read(DATA / arm / "launch.json")), "wrong launch"
    )
    return log


def same_solution(a, b):
    # The input files can differ. Use exact root inclusion, not a tolerance.
    a, b = a["arithmetic"], b["arithmetic"]
    require(a["mass_box"] == b["mass_box"], "different mass order")
    err = Q(b["posterior_radius"])
    for k in ("x", "y", "half"):
        c = sum(map(Q, b["root_box"][k])) / 2
        lo, hi = map(Q, a["root_box"][k])
        require(lo < c - err <= c + err < hi, "same root not established")
    require(I(*a["T_star"]).overlaps(I(*b["T_star"])), "period conflict")


def evaluate(arm, plan, pred, integrate):
    log = audit_trials(arm, plan)
    d = DATA / arm
    path = d / "proof.json"
    p = physical(d / "launch.json", path, read(path), integrate)
    ev = events.check(p["event_log"], p)
    validate_word(ev, 12)
    w, points = phase_test(ev, plan)
    parent = read(events.PARENT)
    delta = I(*p["arithmetic"]["T_star"]) / 12 - I(*parent["arithmetic"]["T_star"]) / 2
    test = score(pred, (delta.lo, delta.hi), points)
    require(
        test == score(pred, (delta.lo, delta.hi), list(reversed(points))), "asymmetric score"
    )
    hit = test["both"] and test["inside"] and w[1] == pred["j"]
    candidate = next(a["negative"] for a in plan["table"] if a["q"] == 12)
    before = as_box(candidate["model_shift"], candidate["scale"])
    old = delta - before
    x, y = points[0]
    window = (
        min(abs(y[0]), abs(y[1])) * 100 > 54 * max(abs(x[0]), abs(x[1]))
        and y[0] * y[1] > 0
        and max(map(abs, (*x, *y))) < Q(15, 10000)
        and max(min(map(abs, x)), min(map(abs, y))) > Q(1, 10**6)
    )
    old_pass = (
        window
        and w == candidate["k"]
        and old.abs_upper() * 4 <= 3 * before.abs_lower()
        and delta.hi < 0
    )
    model = as_box(pred["model"], pred["scale"])
    err = (delta - model).abs_upper() / delta.abs_lower()
    return p, dict(
        arm=arm,
        cpu=log["cpu"],
        first=log["selected"],
        primitive_q=ev["least_marked_period"],
        raw_count=len(ev["word"]),
        winding=w,
        period=packed(I(*p["arithmetic"]["T_star"])),
        shift=packed(delta),
        axis_target=hit,
        axis_test=test,
        axis_relative_error_ceiling_ppm=-((-err * 10**6) // 1),
        own_forecast=(None if arm == "ordinary" else old_pass if arm == "two-mode" else hit),
        spectrum=p["arithmetic"]["spectrum"]["classification"],
    )


def experiment(integrate=False, alternate=True, control=False):
    getcontext().prec = 100
    source = HERE / "axis-plan.json"
    require(hashlib.sha256(source.read_bytes()).hexdigest() == PIN, "different holdout")
    pred = prediction()
    require(pred == read(source), "model differs")
    plan = source_check()
    roots, rows = {}, {}
    for arm in ARMS:
        roots[arm], rows[arm] = evaluate(arm, plan, pred, integrate)
    same_solution(roots["ordinary"], roots["axis"])
    require(
        not I(*roots["axis"]["arithmetic"]["T_star"]).overlaps(
            I(*roots["two-mode"]["arithmetic"]["T_star"])
        ),
        "unresolved duplicate",
    )
    if alternate:
        d = DATA / "axis"
        arb = physical(d / "launch.json", d / "arb.json", read(d / "arb.json"), control)
        main = roots["axis"]
        require(match.compare(main, arb)["same_local_root"], "alternate flight mismatch")
        compare_flights(
            main,
            arb,
            events.check(main["event_log"], main),
            events.check(arb["event_log"], arb),
        )
    return dict(
        scale=10**28,
        per_arm_seconds=BUDGET,
        results=rows,
        ordinary_and_axis_identical=True,
        alternate=alternate,
    )


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--integrate", action="store_true", help="also repeat the three primary interval checks"
    )
    p.add_argument(
        "--control", action="store_true", help="recompute the separate all-Arb control"
    )
    opts = p.parse_args()
    data = experiment(opts.integrate, control=opts.control)
    if (DATA / "score.json").exists():
        require(data == read(DATA / "score.json"), "holdout table changed")
    print(json.dumps(data, indent=2))
