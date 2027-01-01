"""Check the S2 period experiment, including trajectories, cuts and order tests.

Default mode reconstructs the claims from archived enclosures. --integrate
cross-checks selected receipts by fresh native calls, without Newton steps.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
LIB = HERE.parents[1] / "verification"
sys.path[:0] = [
    str(p)
    for p in (HERE / "bounds", LIB / "return_events", LIB / "return_proof", LIB / "approach")
]
import assess  # noqa: E402
import compare  # noqa: E402
import events  # noqa: E402
import match  # noqa: E402
import proof  # noqa: E402
from check import summarize  # noqa: E402
from prove import require, unique  # noqa: E402
from rational import Interval as I  # noqa: E402

DATA = HERE / "examples"
PLAN = HERE / "plan.json"
SOURCE = "805391269b4aac50f7c2086d5adb44c71e1c605bafee46bfa27f4e0a8f81556f"
CREDIT = (
    "Plato machine (by Konstantin Maltsev). AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2."
)
WORD = "32121212121212123"
PAIRS = {14: ("14-positive-0", "14-negative-6"), 26: ("26-positive-307", "26-negative-5")}
# q, requested model side, origin. A fitted winding is never substituted.
CASES = {
    "14-positive-0": (14, "positive", "direct"),
    "14-negative-6": (14, "negative", "direct"),
    "probe-223": (14, "negative", "follow-up"),
    "22-control": (22, "negative", "direct"),
    "22-counter": (22, "negative", "direct"),
    "26-positive-307": (26, "positive", "radial"),
    "26-negative-5": (26, "negative", "direct"),
}


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    return json.loads(p.read_bytes(), object_pairs_hook=unique)


def packed(z, scale=10**28):
    return [math.floor(z.lo * scale), math.ceil(z.hi * scale)]


def as_box(pair, scale):
    return I(Q(pair[0], scale), Q(pair[1], scale))


def source_check():
    require(digest(PLAN) == SOURCE, "unrecognized pre-search plan")
    plan = assess.frozen(PLAN)
    require(
        plan["G"] == 1
        and plan["energy"] == -1
        and tuple(map(Q, plan["masses"])) == events.MASS,
        "incorrect convention",
    )
    return plan


def validate_word(a, q):
    require(a["least_marked_period"] == q and a["chi"] == (2 if q == 1 else 1), "wrong clock")
    n = q // 2 if q > 1 else 1
    require(
        len(a["marks"]) == n + 1
        and all(
            r["mark"] == j and r["orientation"] == (-1) ** j for j, r in enumerate(a["marks"])
        ),
        "reflection",
    )
    require(
        a["half_blocks"] == [WORD] * n and a["word"] == WORD * (n * 2), "unexpected raw word"
    )
    require(
        len(a["syzygies"]) == 34 * n
        and "".join(str(s["middle"]) for s in a["syzygies"]) == a["word"],
        "crossing omitted",
    )


def physical(launch, receipt, stored, integrate):
    p = proof.inspect(launch, stored)
    require(
        p["least_labelled_period"] is True and p["parameters"][5] == 0,
        "requires direct inclusion without corrections",
    )
    if integrate:
        pars = p["parameters"]
        fresh = proof.prove(launch, p["profile"], pars[3], 0, p["monitors"], pars[6])
        require(match.compare(p, fresh)["same_local_root"], "new root differs")
        f = events.check(fresh["event_log"], fresh, parent=receipt.parent.name == "parent")
        a = events.check(p["event_log"], p, parent=receipt.parent.name == "parent")
        require(
            a["word"] == f["word"] and a["least_marked_period"] == f["least_marked_period"],
            "fresh event disagreement",
        )
        for x, y in zip(a["syzygies"], f["syzygies"], strict=True):
            require(
                x["middle"] == y["middle"]
                and max(x["time"][0], y["time"][0]) <= min(x["time"][1], y["time"][1]),
                "fresh root or crossing differs",
            )
        compare_flights(p, fresh, a, f)
    return p


def compare_flights(archived, fresh, a, f):
    """A matched root must agree in both timing and section observables."""
    require(a["mass_box"] == f["mass_box"] and a["chi"] == f["chi"], "fresh mass or clock")
    require(a["scale"] == f["scale"], "event scale")
    for u, v in zip(a["marks"], f["marks"], strict=True):
        require(u["orientation"] == v["orientation"], "fresh orientation")
        for x, y in zip(
            u["chart"] + [u["normalized_time"]],
            v["chart"] + [v["normalized_time"]],
            strict=True,
        ):
            require(max(x[0], y[0]) <= min(x[1], y[1]), "disjoint marker")
    for group in ("dilation_zeros", "syzygies"):
        for x, y in zip(a[group], f[group], strict=True):
            require(
                max(x["time"][0], y["time"][0]) <= min(x["time"][1], y["time"][1]), "event time"
            )
    if a["least_marked_period"] > 1:
        require(events.winding(a)["winding"] == events.winding(f)["winding"], "fresh winding")
        parent = I(*read(events.PARENT)["arithmetic"]["T_star"])

        def shift(r):
            q = a["least_marked_period"]
            return I(*r["arithmetic"]["T_star"]) / q - parent / 2

        left, right = shift(archived), shift(fresh)
        require(
            not left.contains(0) and not right.contains(0) and left.overlaps(right),
            "fresh shift",
        )

    def geometry(p):
        return compare.line(summarize(p, p["approach_log"]))

    old, new = geometry(archived), geometry(fresh)
    require(all(old[k].overlaps(new[k]) for k in old), "fresh minima")
    require(
        archived["arithmetic"]["spectrum"]["classification"]
        == fresh["arithmetic"]["spectrum"]["classification"],
        "fresh stability",
    )


def case(key, variant, plan, integrate=False):
    q, target, source = CASES.get(key, (1, None, "parent"))
    d = DATA / key
    launch = d / "launch.json" if q != 1 else LIB / "arb_mass/examples/inputs/S2.json"
    receipt = d / (variant + ".json")
    p = physical(launch, receipt, read(receipt), integrate)
    ev = events.check(p["event_log"], p, parent=q == 1)
    validate_word(ev, q)
    geom = summarize(p, p["approach_log"])
    branch = p["arithmetic"]
    require(
        branch["spectrum"]["classification"] == ("simple_elliptic" if q == 1 else "unstable"),
        "spectrum",
    )
    saved = dict(
        case=key,
        variant=variant,
        origin=source,
        sha256=digest(receipt),
        launch_sha256=digest(launch),
        q=q,
        chi=ev["chi"],
        blocks=ev["half_blocks"],
        word=ev["word"],
        steps=p["counts"]["steps"],
        mass_bits=p["parameters"][6],
        period=geom["period"],
        minimum=geom["minimum"],
        spectrum=branch["spectrum"]["classification"],
    )
    require(saved["mass_bits"] == (310 if variant == "mass" else 0), "wrong mass domain")
    if q == 1:
        original = dict(read(events.PARENT), record_sha256=digest(events.PARENT))
        require(match.compare(p, original)["same_local_root"], "parent centre")
    else:
        w = events.winding(ev)
        clock = assess.evaluate(launch, receipt, q, target, verify_marks=False)
        require(
            clock["q"] == q and clock["chi"] == ev["chi"] and clock["shift_sign"] != 0,
            "undecided clock",
        )
        # Independent direct period subtraction and the stationary-action check.
        direct = I(*branch["T_star"]) / q - I(*read(events.PARENT)["arithmetic"]["T_star"]) / 2
        shift = as_box(clock["shift"], clock["scale"])
        require(direct.overlaps(shift) and not direct.contains(0), "period disagreement")
        xy = ev["marks"][-1]["chart"][:2]
        far = dict(
            zip(("x", "y"), [[str(Q(x, ev["scale"])) for x in col] for col in xy], strict=True)
        )
        modes = assess.normalized_modes(
            far, read(events.PARENT)["arithmetic"]["root_box"], plan
        )
        other = assess.cone(modes)
        expected = 1 if target == "positive" else -1
        saved.update(
            shift=packed(shift),
            window=clock["window"],
            opposite_window=other,
            winding=w["winding"],
            winding_gcd=w["gcd"],
            cut_scale=w["scale"],
            cut_bounds=[r["cut_gap_lower"] for r in w["modes"]],
            requested=clock["forecast_winding"],
            target=target,
            sign=clock["shift_sign"],
            matched=dict(
                window=clock["window"] == target,
                sign=clock["shift_sign"] == expected,
                winding=clock["forecast_winding"] == w["winding"],
            ),
            model_margin=packed(
                I(Q(clock["frozen_prediction"]["sign_margin_lower"], clock["scale"]))
            )[0],
        )
    return p, ev, saved


def agree(row, other):
    for field in ("q", "chi", "word", "sign", "window", "opposite_window", "winding"):
        require(row[field] == other[field], "inconsistent " + field)
    require(
        as_box(row["shift"], 10**28).overlaps(as_box(other["shift"], 10**28)),
        "time disagreement",
    )


def pair(left, right):
    require(left["q"] == right["q"] and left["chi"] == right["chi"] == 1, "incomparable clocks")
    require(
        left["word"] == right["word"] and left["mass_bits"] == right["mass_bits"],
        "different word or mass domain",
    )
    require(left["window"] == "positive" and right["window"] == "negative", "wrong cones")
    require(left["shift"][0] > 0 > right["shift"][1], "expected strict opposite shifts")
    test = compare.difference(left, right)
    require(test["distinct_by_period"] and test["distinct_by_geometry"], "missing separation")
    return test


def variants(key):
    if key in PAIRS[14]:
        return ("proof", "repeat", "mass", "arb")
    if key == "probe-223":
        return ("proof", "repeat")
    return ("proof",)


def generate(integrate=frozenset()):
    plan = source_check()
    results = {}
    checks = {}
    logs = {}
    for key in ("parent", *CASES):
        for name in variants(key):
            ref = key + "/" + name
            p, e, row = case(key, name, plan, ref in integrate)
            if name == "proof":
                original = p
                results[key] = row
                logs[key] = e
            else:
                identity = match.compare(original, p)
                require(identity["same_local_root"], "root not identified")
                agree(results[key], row)
                checks[ref] = dict(result=row, identity=identity)
            print(
                f"{ref}  q={row['q']}  shift sign={row.get('sign', 0):+d}  "
                f"word length={len(row['word'])}  winding={row.get('winding', [])}",
                flush=True,
            )

    comparisons = [
        dict(left=i, right=j, **compare.difference(results[i], results[j]))
        for i, j in combinations(results, 2)
    ]
    require(all(c["distinct_by_period"] for c in comparisons), "inseparable normalized periods")
    pairs = {str(q): pair(results[a], results[b]) for q, (a, b) in PAIRS.items()}
    mass = pair(*(checks[key + "/mass"]["result"] for key in PAIRS[14]))
    require(mass["opposed_second_inertia"], "extrema order")
    require(
        checks["14-positive-0/mass"]["result"]["opposite_window"] == "negative",
        "two-brake obstruction",
    )
    probe = results["probe-223"]
    require(
        probe["window"] == "negative"
        and probe["opposite_window"] == "positive"
        and probe["sign"] == 1
        and probe["matched"]["winding"],
        "phase control",
    )
    require(
        results["22-counter"]["window"] == "positive" and results["22-counter"]["sign"] == -1,
        "holdout sign",
    )
    require(results["14-negative-6"]["winding_gcd"] == 2, "lift control")
    require(
        results["14-positive-0"]["model_margin"] > 0
        and results["14-negative-6"]["model_margin"] > 0,
        "pair model residual",
    )
    return dict(
        format="s2.checked-returns.v1",
        credit=CREDIT,
        source=SOURCE,
        energy=-1,
        shift_scale=10**28,
        cases=results,
        controls=checks,
        comparisons=comparisons,
        opposite_pairs=pairs,
        mass_comparison=mass,
    ), logs


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--integrate",
        nargs="+",
        metavar="CASE/PROFILE",
        help="fresh verification for the listed receipts, or all",
    )
    p.add_argument(
        "-o", "--output", type=Path, help="new directory for the matrix, events and summary"
    )
    args = p.parse_args()
    if args.output:
        require(not args.output.exists(), "use a new directory")
    pool = {k + "/" + v for k in ("parent", *CASES) for v in variants(k)}
    replay = pool if args.integrate == ["all"] else set(args.integrate or [])
    require(replay <= pool, "unknown replay ID")
    print(f"Fresh integrations: {len(replay)}. Other flow bounds are taken from the receipts.")
    data, logs = generate(replay)
    archived = HERE / "observations.json"
    if archived.exists():
        require(data == read(archived), "different result table")
    if args.output:
        args.output.mkdir()
        (args.output / "observations.json").write_text(
            json.dumps(data, indent=2, ensure_ascii=False) + "\n"
        )
        for key, e in logs.items():
            (args.output / (key + ".events.json")).write_text(
                json.dumps(e, indent=2, ensure_ascii=False) + "\n"
            )
        with (args.output / "table.csv").open("x", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(
                [
                    "case",
                    "q",
                    "chi",
                    "T_star_lo",
                    "T_star_hi",
                    "shift_lo_1e28",
                    "shift_hi_1e28",
                    "launch_sector",
                    "second_sector",
                    "i",
                    "j",
                    "events",
                ]
            )
            for k, s in data["cases"].items():
                writer.writerow(
                    [
                        k,
                        s["q"],
                        s["chi"],
                        *s["period"],
                        *s.get("shift", ["", ""]),
                        s.get("window", ""),
                        s.get("opposite_window", ""),
                        *s.get("winding", ["", ""]),
                        len(s["word"]),
                    ]
                )
    print("Verified the q = 14 and q = 26 pairs and the q = 14, 22 sign reversals.")


if __name__ == "__main__":
    main()
