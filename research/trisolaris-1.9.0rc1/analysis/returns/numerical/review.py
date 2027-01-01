"""Review the numerical trial records without running trajectory integrations."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
from collections import Counter
from decimal import Decimal as D
from decimal import getcontext
from pathlib import Path

from direct import PLAN, ROOT, clock, write
from s2shoot import HERE, MASSES, binding, require, residual

RECORDED = HERE / "observations.json.gz"
CUTOFFS = {"float": D("1e-8"), "middle": D("1e-15"), "wide": D("1e-42")}


def unique(items):
    require(len(dict(items)) == len(items), "duplicate JSON key")
    return dict(items)


def read(path):
    b = path.read_bytes()
    if path.suffix == ".gz":
        b = gzip.decompress(b)
    return json.loads(b, object_pairs_hook=unique)


def as_decimal(z):
    return tuple(map(D, z))


def coordinates(r):
    return tuple(D(r[k]) for k in ("x", "y", "T"))


def history(rows, seed, profiles, passed):
    require(rows and coordinates(rows[0]) == seed, "wrong initial coordinates")
    p = None
    iterations = 0
    for v in rows:
        kp = v["profile"]
        require(
            kp in profiles
            and D(v["residual"]) >= 0
            and D(v["sampled_distance"]) > 0
            and type(v["steps"]) is int
            and v["steps"] > 0,
            "malformed trial record",
        )
        if p is None:
            require(kp == profiles[0], "wrong first stage")
        elif kp == p["profile"]:
            require(
                "damping" in p and D(p["residual"]) >= CUTOFFS[kp], "unexpected Newton step"
            )
            require(D(p["damping"]) in {D(1) / (1 << i) for i in range(9)}, "damping")
            iterations += 1
        else:
            require(
                profiles.index(kp) == profiles.index(p["profile"]) + 1
                and D(p["residual"]) < CUTOFFS[p["profile"]]
                and coordinates(v) == coordinates(p),
                "invalid handover",
            )
        p = v
    require("damping" not in p and iterations <= 32, "iteration limit")
    if passed:
        require(
            p["profile"] == profiles[-1] and D(p["residual"]) < CUTOFFS[profiles[-1]],
            "incorrect stopping rule",
        )
    return iterations


def check_summary(summary, assess, z, q):
    data = dict(
        invariant_period=z[2] * binding(*z[:2]) ** D("1.5"),
        residual=D(summary["residual"]),
        word=summary["word"],
        sampled_distance=D(summary["sampled_distance"]),
    )
    require(all(c in "123" for c in data["word"]), "bad middle label")
    expected = assess(z, q, data)
    require(
        as_decimal(summary["z"]) == z
        and as_decimal(summary["modes"]) == tuple(expected["modes"]),
        "modal mismatch",
    )
    require(
        D(summary["shift"]) == expected["shift"]
        and summary["same_word"] is expected["same_word"]
        and summary["zone"] == expected["zone"],
        "shift or cone mismatch",
    )


def validate(data):
    plan = read(PLAN)
    digest = hashlib.sha256(PLAN.read_bytes()).hexdigest()
    require(
        data["plan"] == digest and data["format"] == "trisolaris.direct.v1",
        "wrong plan or format",
    )
    require(
        plan["source"]["verification/normal_form/roots/S2.json"]
        == hashlib.sha256(ROOT.read_bytes()).hexdigest(),
        "wrong root",
    )
    assess = clock(plan)
    trials = {}
    expected = {
        (q, s, i) for q in (14, 22, 26) for s in ("positive", "negative") for i in range(8)
    }
    rows = data["runs"]
    require(len(rows) == len(expected), "expected all attempts")
    for r in rows:
        key = (q, s, i) = r["q"], r["target"], r["index"]
        require(key in expected and key not in trials and r["plan_sha"] == digest, "identity")
        target = next(t for t in plan["table"] if t["q"] == q)[s]
        require(
            r["aim"] == target["k"] and r["seed"] == target["seeds"][i],
            "seed or winding target",
        )
        require(all(math.isfinite(r[k]) and r[k] > 0 for k in ("cpu_s", "wall_s")), "timing")
        require(r["status"] in ("unresolved", "numerical_only"), "unsupported claim")
        ok = r["status"] == "numerical_only"
        count = history(r["history"], coordinates(r["seed"]), ["float", "middle"], ok)
        if ok:
            z = coordinates(r["history"][-1])
            check_summary(r, assess, z, q)
            require(
                D(r["residual"]) == D(r["history"][-1]["residual"]),
                "terminal velocity mismatch",
            )
            require(
                r["in_cone"] is (s == r["zone"])
                and r["expected_shift"] is (D(r["shift"]) * (1 if s == "positive" else -1) > 0),
                "acceptance fields",
            )
        else:
            require(bool(r.get("reason")) and "z" not in r, "unresolved row")
        trials[key] = r, count
    names = {
        f"14-{s}-{i}"
        for (q, s, i), (r, n) in trials.items()
        if q == 14 and r.get("expected_shift") and r["in_cone"] and r["same_word"]
    }
    require(set(data["refinements"]) == names, "wrong refinement selection")
    for name, polish in data["refinements"].items():
        _, s, i = name.split("-")
        seed, n = trials[14, s, int(i)]
        root = polish["launch"]
        diag = polish["log"]
        require(
            root["masses"] == list(MASSES) and type(root["G"]) is int and root["G"] == 1,
            "changed masses",
        )
        require(all(math.isfinite(diag[k]) and diag[k] > 0 for k in ("wall", "cpu")), "timing")
        require(
            n + history(diag["history"], as_decimal(seed["z"]), ["wide"], True) <= 32,
            "combined step limit",
        )
        z = coordinates(root)
        require(coordinates(diag["history"][-1]) == z, "displayed launch mismatch")
        check_summary(diag["summary"], assess, z, 14)
        fr = diag["flight"]
        require(
            fr["profile"] == "wide" and D(fr["residual"]) == D(diag["history"][-1]["residual"]),
            "refinement mismatch",
        )
        require(
            D(fr["t"]) == D(round(z[2] / 2 * (1 << 208))) / (1 << 208)
            and D(fr["residual"]) == residual(dict(state=as_decimal(fr["state"])))
            and D(fr["residual"]) < D("1e-42"),
            "wide residual",
        )
        require(
            diag["summary"]["word"] == fr["word"]
            and D(diag["summary"]["residual"]) == D(fr["residual"]),
            "flight summary",
        )
        prev = {"a": D(0), "d": D(0)}
        labels = []
        # A syzygy and a dilation crossing may coincide. The worker
        # emits the two observables separately inside each time step.
        for event in fr["events"]:
            require(
                event["kind"] in {"a+", "a-", "d+", "d-"}
                and prev[event["kind"][0]] < D(event["t"]) <= D(fr["t"]),
                "event order",
            )
            prev[event["kind"][0]] = D(event["t"])
            if event["kind"].startswith("a"):
                x, y, a, b = as_decimal(event["state"][:4])
                t = x * a + y * b
                labels.append("3" if t < 0 else ("1" if x * x + y * y < t else "2"))
        require("".join(labels) == fr["word"], "middle labels")
    return trials


def report(data):
    trials = validate(data)
    print("Stored numerical outputs only. No interval conclusion.")
    for q in (14, 22, 26):
        for s in ("positive", "negative"):
            group = [r for (k, a, _), (r, n) in trials.items() if (k, a) == (q, s)]
            print(
                q,
                s,
                len(group),
                f"CPU {sum(r['cpu_s'] for r in group):.3f}s",
                dict(Counter(r.get("reason", r.get("zone")) for r in group)),
            )
    print("Refined cases with shift and target cone")
    for label, v in data["refinements"].items():
        d = v["log"]
        print(
            label,
            f"CPU {d['cpu']:.3f}s",
            d["summary"]["zone"],
            f"{float(d['summary']['shift']):.12g}",
        )


def main():
    getcontext().prec = 100
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extract", type=Path)
    args = p.parse_args()
    data = read(RECORDED)
    report(data)
    if args.extract:
        args.extract.mkdir()
        for label, v in data["refinements"].items():
            write(args.extract / (label + ".json"), v["launch"])


if __name__ == "__main__":
    main()
