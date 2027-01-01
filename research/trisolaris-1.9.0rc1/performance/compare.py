"""Within-input, counterbalanced timing of complete native shooting legs.

Inputs come from certified centres, not reference integration answers.
"""

import argparse
import gzip
import hashlib
import itertools
import json
import os
import platform
import resource
import statistics
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "verification" / "arb_chain"))
from chain import A, ctx, prepare, read  # noqa: E402

CASES = (
    ("S0068_7_3_1", 0),
    ("S0028_41_30_-1", 39),
    ("S0003_28_15_1", 11),
    ("S1367_34_13_1", 67),
)
NAMES = ("original", "diagonals", "rust")
ORDERS = list(itertools.permutations(NAMES))


def digest(b):
    return hashlib.sha256(b).hexdigest()


def cases():
    ctx.prec = 352
    for key, i in CASES:
        filename = ROOT / "atlas/proofs" / (key + ".json.gz")
        p = json.loads(gzip.decompress(filename.read_bytes()))["witness"]
        x = [[read(z) for z in row] for row in p["center"]]
        e = read(p["energy"])
        radius = A((1, -p["radius_exponent"]))
        for mode, cfg in (
            ("proof", p["profile"]),
            ("shoot", (227, 55, 30, 0.099)),
            ("linear", (170, 36, 28, 0.108)),
        ):
            text = prepare(x[i // 2], e, i, len(x), mode, cfg, radius)[0]
            yield key, i, mode, (text + "\n").encode()


def measure(binary, text):
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    t0 = time.monotonic_ns()
    v = subprocess.run([binary], input=text, capture_output=True)
    elapsed = time.monotonic_ns() - t0
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = round(1e9 * ((after.ru_utime - before.ru_utime) + (after.ru_stime - before.ru_stime)))
    if v.returncode != 0 or v.stderr or not v.stdout:
        raise RuntimeError(str(v.stderr[:250]))
    return v.stdout, dict(
        cpu_ns=cpu, elapsed_ns=elapsed, steps=int(v.stdout.split()[1]), sha256=digest(v.stdout)
    )


def summary(rows):
    samples = {}
    for a in rows:
        case = a["case"], a["mode"]
        group = samples.setdefault(case, [])
        if len({r["sha256"] for r in a["measurements"].values()}) != 1:
            raise ValueError("different output")
        if sorted(a["order"]) != sorted(NAMES) or len(a["measurements"]) != 3:
            raise ValueError("missing arm")
        if (
            group
            and group[0]["measurements"]["original"]["sha256"]
            != a["measurements"]["original"]["sha256"]
        ):
            raise ValueError("changed response")
        group.append(a)
    if set(samples) != {
        (key, mode) for key, _ in CASES for mode in ("linear", "proof", "shoot")
    }:
        raise ValueError("missing input")
    for group in samples.values():
        if sorted(tuple(r["order"]) for r in group) != sorted(ORDERS):
            raise ValueError("missing permutation")
    result = {}
    for mode in ("all", "proof", "shoot", "linear"):
        data = [x for (_, m), x in samples.items() if mode == "all" or m == mode]
        result[mode] = {}
        for col in ("cpu_ns", "elapsed_ns"):
            seconds = {
                name: sum(
                    statistics.median(t["measurements"][name][col] for t in group)
                    for group in data
                )
                / 1e9
                for name in NAMES
            }
            ratio = {name: seconds["original"] / v for name, v in seconds.items()}
            result[mode][col.removesuffix("_ns")] = dict(seconds=seconds, relative_speed=ratio)
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in NAMES:
        ap.add_argument(name, type=Path)
    ap.add_argument("-o", "--out", type=Path, required=True)
    args = ap.parse_args()
    binaries = {k: getattr(args, k).resolve() for k in NAMES}
    hashes = {k: digest(f.read_bytes()) for k, f in binaries.items()}
    args.out.mkdir()
    config = dict(
        executables=hashes,
        machine=platform.machine(),
        platform=platform.platform(),
        python=platform.python_version(),
        orders=ORDERS,
        cases=CASES,
    )
    (args.out / "settings.json").write_text(json.dumps(config, indent=2) + "\n")
    records = []
    workload = list(cases())
    with (args.out / "calls.jsonl").open("x", buffering=1) as out:
        for j in range(len(ORDERS)):
            for i, (key, leg, mode, request) in enumerate(workload):
                order = ORDERS[(i + j) % len(ORDERS)]
                row = dict(
                    case=key,
                    leg=leg,
                    mode=mode,
                    order=order,
                    round=j,
                    request=digest(request),
                    load_1m=os.getloadavg()[0],
                    measurements={},
                )
                output = None
                for name in order:
                    raw, measurements = measure(binaries[name], request)
                    if output is not None and raw != output:
                        raise ValueError("Native numerical difference")
                    output = raw
                    row["measurements"][name] = measurements
                print(json.dumps(row), file=out)
                records.append(row)
            print("Finished permutation round", j + 1, flush=True)
    if hashes != {k: digest(f.read_bytes()) for k, f in binaries.items()}:
        raise ValueError("Build changed")
    (args.out / "summary.json").write_text(json.dumps(summary(records), indent=2) + "\n")


if __name__ == "__main__":
    main()
