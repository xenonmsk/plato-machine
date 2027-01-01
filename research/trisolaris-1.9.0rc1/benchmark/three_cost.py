"""Compare three kernel builds on the same historical finalizer inputs."""

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path
from statistics import median
from time import process_time

from confirmation_cost import HERE, digest, measure, signature

ORDER = ("original", "previous", "current", "current", "previous", "original")


def compare(folder):
    times = {mode: [] for mode in ORDER}
    cpu = {mode: [] for mode in ORDER}
    first = None
    for i, mode in enumerate(ORDER, 1):
        trial = json.loads((folder / f"{i}-{mode}.json").read_bytes())
        times[mode].append(trial["time"])
        cpu[mode].append(trial["process_s"])
        rows = signature(trial)
        if first is None:
            first = rows
        if rows != first:
            raise ValueError("A numerical field, rejection or native response changed")
    if (
        len(first) != 4
        or first[0].get("reason") != "capacity"
        or not all("root" in r for r in first[1:])
    ):
        raise ValueError("Unexpected control outcomes")

    def report(source):
        v = {k: median(t) for k, t in source.items()}
        return dict(
            samples=source,
            medians=v,
            original_ratio=v["original"] / v["current"],
            previous_ratio=v["previous"] / v["current"],
        )

    return dict(
        order=ORDER,
        elapsed=report(times),
        process=report(cpu),
        equal=True,
        native_calls=sum(len(r["steps"]) for r in first),
        passes=3,
        failures=1,
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("build", type=Path, nargs="+")
    ap.add_argument("-o", "--output", type=Path, required=True)
    ap.add_argument("--child", action="store_true", help=argparse.SUPPRESS)
    opt = ap.parse_args()
    fixture = HERE / "confirmation-inputs.json"
    if opt.child:
        import methods  # noqa: F401  (warm import outside the process timer)

        start = process_time()
        row = measure(opt.build[0], fixture)
        row["process_s"] = process_time() - start
        with opt.output.open("x") as f:
            print(json.dumps(row, indent=2), file=f)
        return
    folders = dict(zip(ORDER[:3], opt.build, strict=True))
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        MKL_NUM_THREADS="1",
    )
    out = opt.output
    out.mkdir()
    meta = dict(
        fixture=digest(fixture),
        finalizer=digest(HERE / "methods.py"),
        builds={
            k: {str(n): digest(p / f"flow{n}.so") for n in (128, 256)}
            for k, p in folders.items()
        },
    )
    (out / "inputs.json").write_text(json.dumps(meta, indent=2) + "\n")
    for i, k in enumerate(ORDER, 1):
        path = out / f"{i}-{k}.json"
        subprocess.run(
            [sys.executable, __file__, folders[k], "-o", path, "--child"], env=env, check=True
        )
        print(i, k, json.loads(path.read_bytes())["time"], flush=True)
    info = compare(out)
    (out / "summary.json").write_text(json.dumps(info, indent=2) + "\n")
    print(json.dumps(info))


if __name__ == "__main__":
    main()
