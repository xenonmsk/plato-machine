"""Compare the same high-precision finalizer with two trusted kernel builds.

Each run starts a separate Python process. No numerical output from an
earlier run is given to any later integrator. The fixture provides only
uncorrected floating-point triples, with one expected capacity failure.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
ORDER = ("old1", "new1", "new2", "old2")


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def measure(build, inputs):
    import methods

    methods.BUILD = build.resolve()
    source = methods.call
    tls = threading.local()

    def trace(x, y, t, mode, derivative=False, peak=0, bits=128, factor=None):
        info = dict(
            bits=bits, der=derivative, mode=mode, z=[round(v * (1 << bits)) for v in (x, y, t)]
        )
        tls.row["steps"].append(info)
        start = time.monotonic()
        try:
            answer = source(x, y, t, mode, derivative, peak, bits, factor)
            info.update(steps=answer[0], sha=hashlib.sha256(str(answer).encode()).hexdigest())
            return answer
        finally:
            info["s"] = time.monotonic() - start

    def run(item):
        index, point = item
        tls.row = dict(row=index, steps=[])
        start = time.monotonic()
        try:
            tls.row["root"] = methods.final(point)
        except methods.Rejected as exc:
            tls.row["reason"] = str(exc)
        tls.row["elapsed"] = time.monotonic() - start
        return tls.row

    methods.call = trace
    try:
        points = json.loads(inputs.read_bytes())
        start = time.monotonic()
        with ThreadPoolExecutor(2) as pool:
            results = list(pool.map(run, enumerate(points)))
        return dict(time=time.monotonic() - start, results=results)
    finally:
        methods.call = source


def signature(trial):
    out = []
    for data in trial["results"]:
        row = {k: v for k, v in data.items() if k not in ("elapsed", "steps")}
        row["steps"] = [{k: v for k, v in step.items() if k != "s"} for step in data["steps"]]
        out.append(row)
    return out


def summarize(dir):
    trials = [json.loads((dir / f"{tag}.json").read_bytes()) for tag in ORDER]
    rows = signature(trials[0])
    if any(signature(t) != rows for t in trials[1:]):
        raise ValueError("An outcome, native input or response differs from the reference.")
    if (
        len(rows) != 4
        or rows[0].get("reason") != "capacity"
        or not all("root" in row for row in rows[1:])
    ):
        raise ValueError("Reference outcomes changed. Do not interpret this timing.")
    times = [t["time"] for t in trials]
    old, new = median((times[0], times[3])), median(times[1:3])
    return dict(
        order=ORDER,
        workers=2,
        elapsed=times,
        baseline=old,
        optimized=new,
        ratio=old / new,
        accepted=3,
        rejected=1,
        identical=True,
        native_calls=sum(len(x["steps"]) for x in rows),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "old", type=Path, help="Original benchmark/build folder from commit 0a39708"
    )
    parser.add_argument("new", type=Path, help="Current benchmark/build folder")
    parser.add_argument("-o", "--output", type=Path, required=True)
    parser.add_argument("--child", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    fixture = HERE / "confirmation-inputs.json"
    if args.child:
        with args.output.open("x") as f:
            json.dump(measure(args.old, fixture), f)
        return
    env = os.environ.copy()
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[name] = "1"
    args.output.mkdir()
    files = dict(fixture=digest(fixture), finalizer=digest(HERE / "methods.py"))
    for tag, build in [("old", args.old), ("new", args.new)]:
        files[tag] = {str(b): digest(build / f"flow{b}.so") for b in (128, 256)}
    (args.output / "inputs.json").write_text(json.dumps(files, indent=2) + "\n")
    for tag in ORDER:
        directory = args.old if tag.startswith("old") else args.new
        subprocess.run(
            [
                sys.executable,
                __file__,
                str(directory),
                str(directory),
                "--child",
                "-o",
                str(args.output / f"{tag}.json"),
            ],
            check=True,
            env=env,
        )
    summary = summarize(args.output)
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
