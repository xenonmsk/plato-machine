"""Reconstruct the proposal ledger from saved trials. No flight integration."""

from __future__ import annotations

import argparse
import ast
import gzip
import hashlib
import json
import math
import sys
from collections import Counter
from decimal import Decimal as D
from decimal import getcontext
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "numerical"))
import review  # noqa: E402
from race import ARMS, CAP, HERE, PLAN, RETURNS, SIDES, Proposals, clock, require, sha  # noqa: E402

ARCHIVE = HERE / "trials.json.gz"
DIRECT = RETURNS / "numerical/direct.py"
LABELS = ("14-positive-0", "14-negative-6")
LAUNCH_EPS = D("1e-10")
SHIFT_EPS = D("1e-13")


def formatted(data):
    return (json.dumps(data, indent=2, allow_nan=False) + "\n").encode()


def signature(data):
    return hashlib.sha256(formatted(data)).hexdigest()


def from_folder(folder):
    info = review.read(folder / "before.json")
    data = {"before": info, "inputs": review.read(folder / "inputs.json"), "runs": []}
    for entry in info["orders"]:
        arm = folder / "-".join(entry)
        rows = [
            json.loads(line, object_pairs_hook=review.unique)
            for line in (arm / "attempts.jsonl").read_text().splitlines()
        ]
        data["runs"].append({"run": review.read(arm / "run.json"), "trials": rows})
    return data


def pin_imports(data):
    meta, inputs = data["before"], data["inputs"]
    require(meta["inputs"] == signature(inputs), "changed input manifest")
    require(meta["cap"] == CAP, "changed budget")
    require(
        meta["orders"]
        == [
            [m, str(q), a]
            for m in ("cold", "warm")
            for q in (14, 22)
            for a in (ARMS if (m == "cold") == (q == 14) else ARMS[::-1])
        ],
        "changed order",
    )
    base = RETURNS.parents[1]
    for k in [
        PLAN,
        HERE / "race.py",
        HERE / "protocol.md",
        RETURNS / "forecast.py",
        RETURNS / "numerical/s2shoot.py",
    ]:
        require(inputs[str(k.relative_to(base))] == sha(k), "changed source " + k.name)
    key = str(DIRECT.relative_to(base))
    if sha(DIRECT) != inputs[key]:
        # The CLI-only zero-shift label changed after the timed jobs began.
        source = DIRECT.read_text()
        methods = [
            n
            for n in ast.parse(source).body
            if isinstance(n, ast.FunctionDef) and n.name in {"cpu", "write", "attempt", "clock"}
        ]
        used = "\n".join(ast.get_source_segment(source, n) for n in methods)
        require(
            inputs[key] == "7450d26abdcbabf865994b8ce51dd472f2d4ef6645ad5b5738dd0233aff02805"
            and hashlib.sha256(used.encode()).hexdigest()
            == "5118e9b6dddd5e14bf1231689b94386f1edf8ec014f8945b8f751c09982e7c35",
            "changed correction API",
        )
    for name, expected in review.read(PLAN)["source"].items():
        require(sha(base / name) == expected, "parent hash")


def candidate(row, expected, score, q):
    ok = row["status"] == "numerical"
    require(ok or row["status"] == "unresolved", "invalid numerical status")
    if row["history"]:
        review.history(row["history"], review.coordinates(expected), ["float", "middle"], ok)
    if not ok:
        require(row.get("reason") and row["hit"] is False, "missing reason")
        return False
    require(bool(row["history"]), "missing Newton history")
    last = row["history"][-1]
    review.check_summary(row, score, review.coordinates(last), q)
    require(D(row["residual"]) == D(last["residual"]) < D("1e-15"), "residual")
    sign = 1 if row["side"] == "positive" else -1
    return (
        row["same_word"] and row["zone"] == row["side"] and sign * D(row["shift"]) > SHIFT_EPS
    )


def clock_ok(t):
    return type(t) in (int, float) and math.isfinite(t) and t > 0


def run_check(block, entry, known=None):
    getcontext().prec = 100
    meta, rows = block["run"], block["trials"]
    mode, s, arm = entry
    q = int(s)
    require(
        (meta["arm"], meta["mode"], meta["q"], meta["cap"]) == (arm, mode, q, CAP), "wrong run"
    )
    require(
        all(
            clock_ok(meta[k])
            for k in ("cpu", "wall", "model_and_setup_cpu", "model_and_setup_wall")
        ),
        "invalid setup",
    )
    require(rows and meta["cpu"] >= CAP, "incomplete")
    plan = review.read(PLAN)
    generator = Proposals(q, arm, plan)
    score = clock(plan)
    cost = meta["model_and_setup_cpu"] if mode == "cold" else 0
    wall = meta["model_and_setup_wall"] if mode == "cold" else 0
    outcomes = Counter()
    accepted = []
    links = []
    clusters = {s: [] for s in SIDES}
    for i, r in enumerate(rows):
        require(clock_ok(r["cpu"]) and clock_ok(r["elapsed"]), "clock")
        require(
            cost < CAP
            and cost < r["cpu"] <= meta["cpu"]
            and wall < r["elapsed"] <= meta["wall"],
            "clock order",
        )
        cost, wall = r["cpu"], r["elapsed"]
        require(r["in_budget"] is (cost <= CAP), "cutoff")
        side = SIDES[i % 2]
        seed, key = generator.next(side)
        require(
            (r["index"], r["side"], r["seed"], r["proposal"]) == (i, side, seed, key),
            "wrong proposal",
        )
        point = generator.position(D(seed["x"]), D(seed["y"]))
        require(D("1e-6") < max(map(abs, point)) < D("0.0015"), "initial window")
        hit = candidate(r, seed, score, q)
        require(r["hit"] is hit, "wrong score")
        generator.feedback(side, hit)
        if not r["in_budget"]:
            outcomes["censored"] += 1
            continue
        if hit:
            z = review.as_decimal(r["z"])[:2]
            if all(
                max(abs(a - b) for a, b in zip(z, prev, strict=True)) > LAUNCH_EPS
                for prev in clusters[side]
            ):
                clusters[side].append(z)
            accepted.append(dict(index=i, side=side, cpu=cost, xy=r["z"][:2], shift=r["shift"]))
            if known:
                for label, ref in known.items():
                    if (
                        q == ref["q"]
                        and r["side"] == ref["target"]
                        and all(
                            r[k] == ref[k]
                            for k in ("seed", "z", "history", "shift", "word", "residual")
                        )
                    ):
                        links.append(label)
            outcomes["accepted"] += 1
        elif r["status"] == "unresolved":
            outcomes["unresolved"] += 1
        elif r["zone"] != side:
            outcomes["outside_target"] += 1
        elif not r["same_word"]:
            outcomes["other_word"] += 1
        else:
            outcomes["shift"] += 1
    require(len(rows) == sum(outcomes.values()), "ledger")
    return dict(
        mode=mode,
        q=q,
        arm=arm,
        attempts=len(rows) - outcomes["censored"],
        outcomes=dict(outcomes),
        setup=meta["model_and_setup_cpu"],
        cpu=cost,
        elapsed=wall,
        clusters={s: len(v) for s, v in clusters.items()},
        hits=accepted,
        links=sorted(set(links)),
    )


def linked():
    """Identify identical middle-precision histories before considering any proof."""
    sys.path.insert(0, str(RETURNS / "bounds"))
    from assess import evaluate

    getcontext().prec = 100
    observations = review.read(review.RECORDED)
    trials = review.validate(observations)
    accepted = {}
    for label in LABELS:
        _, side, i = label.split("-")
        example = RETURNS / "examples" / label
        launch, proof = example / "launch.json", example / "proof.json"
        refinement = observations["refinements"][label]
        require(review.read(launch) == refinement["launch"], "refinement mismatch")
        check = evaluate(launch, proof, 14, side)
        require(
            check["window"] == side
            and check["shift_sign"] == (1 if side == "positive" else -1),
            "wrong certified sign",
        )
        require(
            check["clock_verified_from_stored_events"] and check["chi"] == 1, "unverified mark"
        )
        accepted[label] = trials[14, side, int(i)][0]
    # A separate continuation from the fifth zero-based nominal negative
    # proposal at q=22. The target cone and shift are both negative.
    item = review.read(HERE / "control.json")
    control, n = trials[22, "negative", 5]
    require(signature(control) == item["source_sha256"], "control source")
    path = RETURNS / "examples" / "22-control"
    launch, proof = path / "launch.json", path / "proof.json"
    require(sha(proof) == item["proof_sha256"], "control receipt")
    require(
        n
        + review.history(
            item["history"], review.as_decimal(control["z"]), ["middle", "wide"], True
        )
        <= 32,
        "step count",
    )
    z = review.coordinates(review.read(launch))
    require(review.coordinates(item["history"][-1]) == z, "control launch")
    review.check_summary(item["summary"], clock(review.read(PLAN)), z, 22)
    require(
        item["summary"]["same_word"]
        and item["summary"]["residual"] == item["history"][-1]["residual"],
        "control result",
    )
    check = evaluate(launch, proof, 22, "negative")
    require(
        check["window"] == "negative"
        and check["shift_sign"] == -1
        and check["clock_verified_from_stored_events"],
        "control shift",
    )
    accepted["22-control"] = control
    return accepted


def audit(data):
    pin_imports(data)
    order = data["before"]["orders"]
    require(len(order) == len(data["runs"]), "incomplete comparison")
    reference = linked()
    return [run_check(b, e, reference) for b, e in zip(data["runs"], order, strict=True)]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "directory", nargs="?", type=Path, help="race.py output. Default: archived measurements"
    )
    p.add_argument("-o", "--report", type=Path)
    p.add_argument("--pack", type=Path, help="write a new gzip archive after verification")
    opt = p.parse_args()
    data = from_folder(opt.directory) if opt.directory else review.read(ARCHIVE)
    if not opt.directory:
        require(signature(data["before"]) == FROZEN, "wrong original protocol")
        require(sha(ARCHIVE) == ORIGINAL, "changed observations")
    rows = audit(data)
    if opt.report:
        with opt.report.open("x") as f:
            print(json.dumps(rows, indent=2), file=f)
    if opt.pack:
        with opt.pack.open("xb") as f:
            f.write(gzip.compress(formatted(data), mtime=0))
    print("Stored observations and flight bounds assumed. Counts refer to numerical launches.")
    print("mode q arm setup_cpu complete hits plus minus links")
    for r in rows:
        print(
            r["mode"],
            r["q"],
            r["arm"],
            f"{r['setup']:.3f}",
            r["attempts"],
            len(r["hits"]),
            *(r["clusters"][s] for s in SIDES),
            len(r["links"]),
        )


FROZEN = "a26f2e28fad33f4860d860d3d294fdf01c7e2e00251c21615c7f0674598b967a"
ORIGINAL = "6197831725f6f62d8a2182027146eea9d5638d63b769d5419d6d8b5b09504397"

if __name__ == "__main__":
    main()
