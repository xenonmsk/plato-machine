"""Check the S2 transfer, the odd reflected clock and the held-out scores."""

import argparse
import csv
import json
from decimal import getcontext
from fractions import Fraction as Q
from pathlib import Path

from run import ARMS, CAP, HERE, clock, priority, proof

# The runner installs the local proof and forecast paths.
# isort: split
from numerical.review import check_summary, coordinates, history
from phase import brakes
from rule import WORD, plan, require, sha
from score import same_solution
from verify import I, as_box, events, match, packed, read, source_check, summarize

DATA = HERE / "data"
PLAN_SHA = "0b0f34532d755e3d01f99d5adb1916ebf3e7a65d1482251a0d509d5a36cdce27"
SCALE = 10**28


def validate_log(cell, arm, baseline):
    d = DATA / f"q{cell['q']}-{arm}"
    log = read(d / "log.json")
    require(log["arm"] == arm and log["q"] == cell["q"] and log["budget"] == CAP, "scope")
    require(
        log["eligible"] is True and log["status"] == "included" and 0 < log["cpu"] <= CAP,
        "eligibility",
    )
    charged = sum(log[k] for k in ("setup", "search", "refinement", "inclusion"))
    require(0 <= log["cpu"] - charged + 1e-8 < 0.25, "timing")
    elapsed = log["setup"]
    pool = []
    passed = 0
    for i, seed in enumerate(cell[arm]):
        r = read(d / f"{i}.json")
        require(
            i == r["index"] and seed == r["seed"] and elapsed <= r["cpu"] <= log["cpu"],
            "altered first pass",
        )
        elapsed = r["cpu"]
        ok = "reason" not in r
        history(r["history"], coordinates(seed), ["float", "middle"], ok)
        if ok:
            passed += 1
            z = coordinates(r["history"][-1])
            check_summary(r, clock(baseline), z, cell["q"] * cell["chi"])
            rank = priority(r, cell)
            if rank is not None:
                pool.append((rank, z))
    require(pool and log["selected"] == min(pool)[0][1], "wrong winner")
    trace = read(d / "trace.json")
    require(history(trace, min(pool)[1], ["wide"], True) <= 8, "wide budget")
    require(coordinates(trace[-1]) == coordinates(read(d / "launch.json")), "launch handover")
    return dict(cpu=log["cpu"], converged=passed, eligible=len(pool), selected=log["selected"])


def membership(positions, cell):
    low, high = as_box(cell["radius"], cell["scale"]).endpoints()
    low, high = Q(low), Q(high)
    signs = []
    for point in positions:
        on = I(*point[cell["mode"] - 1])
        off = I(*point[2 - cell["mode"]])
        if (
            off.abs_upper() * 100 >= 65 * low
            or on.abs_lower() * 100 <= 55 * high
            or on.abs_upper() * 100 >= 145 * low
        ):
            return False
        signs.append(on.lo > 0)
    return (signs[0] != signs[1]) == (cell["chi"] == 1)


def analyse(p, cell, baseline, broad):
    q, chi = cell["q"], cell["chi"]
    ev = events.check(p["event_log"], p, fold=broad if q % 2 else None)
    require((ev["least_marked_period"], ev["chi"]) == (q, chi), "period convention")
    require(
        ev["half_blocks"] == [WORD] * (q * chi // 2) and ev["word"] == WORD * (q * chi),
        "event word",
    )
    w = events.winding(ev)
    points = brakes(ev, baseline)
    inside = membership(points, cell)
    require(inside == membership(points[::-1], cell), "asymmetric selection")
    alternate = dict(ev)
    from copy import deepcopy

    new = deepcopy(list(reversed(ev["marks"])))
    for j, row in enumerate(new):
        row.update(mark=j, orientation=(-1) ** j)
        row["chart"][2:] = [[-b, -a] for a, b in row["chart"][2:]]
    alternate["marks"] = new
    require(events.winding(alternate)["winding"] == w["winding"], "branch-cut mismatch")
    parent = read(events.PARENT)
    ps = I(*p["arithmetic"]["T_star"])
    delta = ps / (q * chi) - I(*parent["arithmetic"]["T_star"]) / 2
    model = as_box(cell["model"], cell["scale"])
    error = (delta - model).abs_upper()
    require(not model.contains(0), "model touches zero")
    sign = None if delta.contains(0) else 1 if delta.lo > 0 else -1
    band = as_box(cell["band"], cell["scale"])
    fitted = (
        inside
        and w["winding"][cell["mode"] - 1] == cell["j"]
        and sign == cell["sign"]
        and band.lo <= delta.lo <= delta.hi <= band.hi
    )

    def ppm(x):
        return -((-x * 10**6) // 1)

    return dict(
        q=q,
        chi=chi,
        turns=w["winding"],
        mark_steps=len(ev["marks"]) - 1,
        accepted=fitted,
        both_windows=inside,
        certified_sign=sign,
        full_word=ev["word"],
        scale=SCALE,
        period=packed(ps),
        shift=packed(delta),
        error_over_observed_ppm=ppm(error / delta.abs_lower()) if sign else None,
        error_over_forecast_ppm=ppm(error / model.abs_lower()),
        spectral=p["arithmetic"]["spectrum"]["classification"],
        geometry=summarize(p, p["approach_log"])["minimum"],
        recurrence=[packed(I(*v)) for point in points for v in point],
    )


def check(path, launch, fresh):
    archived = proof.inspect(launch, read(path))
    require(archived["parameters"][5] == 0, "numerical correction in certificate")
    if not fresh:
        return archived
    b = archived["parameters"]
    current = proof.prove(launch, archived["profile"], b[3], 0, archived["monitors"], b[6])
    require(match.compare(archived, current)["same_local_root"], "different root")
    return current


def study(fresh=False):
    from flight import box
    from modes import eigen, reduced
    from panel import scan, turn

    getcontext().prec = 100
    baseline = source_check()
    data = plan()
    require(
        sha(HERE / "plan.json") == PLAN_SHA and data == read(HERE / "plan.json"),
        "different preregistration",
    )
    broad = check(DATA / "q3-envelope.json", DATA / "q3-axis/launch.json", fresh)
    sample = []
    for c in data["cases"]:
        q = c["q"]
        roots = []
        for arm in ARMS:
            d = DATA / f"q{q}-{arm}"
            p = check(d / "proof.json", d / "launch.json", fresh)
            require(
                p["profile"] == "exact"
                and p["parameters"][3] == 148
                and p["parameters"][6] == 0,
                "trial profile",
            )
            counts = validate_log(c, arm, baseline)
            r = analyse(p, c, baseline, broad)
            sample.append(dict(arm=arm, **counts, **r))
            roots.append(p)
        same_solution(*roots)
        if q == 8:
            controls = []
            for variant in ("mass", "arb"):
                a = check(DATA / f"q8-{variant}.json", d / "launch.json", fresh)
                require(match.compare(p, a)["same_local_root"], "alternate root discrepancy")
                expected = ("deep", 310) if variant == "mass" else ("lagrange", 0)
                require((a["profile"], a["parameters"][6]) == expected, "wrong control profile")
                result = analyse(a, c, baseline, broad)
                require(
                    result["turns"] == r["turns"]
                    and result["full_word"] == r["full_word"]
                    and result["accepted"] == r["accepted"],
                    "alternate word",
                )
                spec = a["arithmetic"]["spectrum"]
                require(
                    spec["classification"] == "simple_elliptic"
                    and spec["nonresonant_through"] == 4,
                    "ellipticity unresolved",
                )
                z = spec["reciprocal_indices"]
                _, _, areas = eigen(reduced(a), list(map(box, z)))
                scan_result = scan(list(map(turn, z)), 256)
                require(
                    scan_result["through"] == 256 and areas[0] > 0 > areas[1],
                    "unresolved planar spectrum",
                )
                controls.append(
                    dict(
                        variant=variant,
                        indices=z,
                        steps=a["counts"]["steps"],
                        mass_bits=a["parameters"][6],
                        signs=[1 if v > 0 else -1 for v in areas],
                        resonances=scan_result,
                        **result,
                    )
                )
    with (HERE.parent / "returns/inventory.csv").open() as f:
        periods = [I(Q(x["period_low"]), Q(x["period_high"])) for x in csv.DictReader(f)]
    require(len(periods) == 10, "previous sample incomplete")
    for row in sample:
        if row["arm"] == "axis":
            periods.append(as_box(row["period"], row["scale"]))
    require(
        len(periods) == 13
        and all(not a.overlaps(b) for i, a in enumerate(periods) for b in periods[:i]),
        "unresolved distinctness",
    )
    return dict(
        scope="Stored flight data assumed unless replayed",
        credit="Plato machine. Direction by Konstantin Maltsev. Mathematics and software by AI agents.",
        cases=sample,
        controls=controls,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--integrate", action="store_true", help="recompute all primary and control flights"
    )
    parser.add_argument("-o", "--output", type=Path)
    args = parser.parse_args()
    result = study(args.integrate)
    archived = HERE / "results.json"
    if archived.exists() and not args.integrate:
        require(result == read(archived), "different scores")
    if args.output:
        with args.output.open("x") as f:
            print(json.dumps(result, indent=2), file=f)
    for r in result["cases"]:
        print(
            r["q"],
            r["arm"],
            r["converged"],
            r["turns"],
            r["accepted"],
            r["error_over_observed_ppm"],
            r["error_over_forecast_ppm"],
            r["spectral"],
        )
    for x in result["controls"]:
        print(x["variant"], x["signs"], x["resonances"]["through"])
