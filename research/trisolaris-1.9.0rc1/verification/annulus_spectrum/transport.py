"""Compute or reload short variational flights attached to the Jacobi proofs."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "annuli"))
from audit import audit, inspect, require, witness  # noqa: E402


def roots():
    records = json.loads((HERE.parent / "annuli/sample/receipts.json").read_bytes())
    audit(records)
    return records


def bind(row, raw):
    return dict(
        root=row["sha256"],
        profile=row["inputs"],
        sha256=hashlib.sha256(raw.encode()).hexdigest(),
        raw=raw,
    )


def integrate(row):
    p, n, steps, power = row["inputs"]
    require(row == witness(row["group"], row["inputs"], row["raw"]), "bad source")
    inspect(row["raw"], row["inputs"])
    data = {s.split()[0]: s.split()[1:] for s in row["raw"].splitlines()}
    text = f"{steps} {power}\n" + "".join(" ".join(data[f"z{j}"]) + "\n" for j in range(4))
    run = subprocess.run(
        [HERE / "build/spectrum"], input=text, text=True, capture_output=True, check=True
    )
    require(not run.stderr and run.stdout.endswith("complete\n"), "failed tangent flight")
    return bind(row, run.stdout)


PAIRS = ((10007, 5), (49999, 7), (97373, 9), (60293, 11))
PLAN_SHA = "83c2e9de3c65313a930afa2ff3057de5549c0bffd4efc572f00051cc51a4b09c"


def holdout():
    require(
        hashlib.sha256((HERE / "predictions.md").read_bytes()).hexdigest() == PLAN_SHA,
        "changed predictions",
    )
    for p, n in PAIRS:
        for k in n, -n:
            yield p, k, 80, 112


def solve(key):
    run = subprocess.run(
        [HERE / "build/quarter", *map(str, key)], capture_output=True, text=True, check=True
    )
    require(not run.stderr, "failed trial shooting")
    inspect(run.stdout, key)
    return witness("held-out", key, run.stdout)
