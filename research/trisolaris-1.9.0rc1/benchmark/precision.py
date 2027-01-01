"""Post-clock refinement. Read only audited seeds. Never supply a catalogue."""

import argparse
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from score import ARMS, check, load, records

SOLVER = Path(__file__).resolve().parents[1] / "verification" / "euler.py"


def jobs(source):
    seen = []
    arms = tuple(load(source / "summary.json")["by_time"])
    check(arms in (ARMS, (*ARMS, "hybrid")), "Unsupported method listing")
    for arm in arms:
        path = source / f"{arm}-seeds.jsonl"
        for i, item in enumerate(records(path), 1):
            key = tuple(float(item[n]) for n in ("vx", "vy", "T_star"))
            if any(max(abs(x - y) for x, y in zip(key, other)) < 1e-12 for other in seen):
                continue
            seen.append(key)
            yield path, i, f"{arm}-{i}"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("audit", type=Path)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("-o", "--output", type=Path, required=True)
    args = ap.parse_args()
    check(1 <= args.workers <= 16, "Invalid worker count")
    check(load(args.audit / "summary.json")["status"] == "complete", "Unfinished run")
    target = args.output
    target.mkdir()
    env = os.environ.copy()
    for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[var] = "1"

    def run(spec):
        path, index, tag = spec
        cmd = [
            sys.executable,
            str(SOLVER),
            str(path),
            "--row",
            str(index),
            "--digits",
            "100",
            "--stability-digits",
            "30",
            "-o",
            str(target / (tag + ".json")),
        ]
        with (target / (tag + ".log")).open("x") as log:
            status = subprocess.run(cmd, env=env, stdout=log, stderr=log).returncode
        return dict(result=tag, passed=status == 0)

    with ThreadPoolExecutor(args.workers) as pool:
        result = list(pool.map(run, jobs(args.audit)))
    print(json.dumps(result, indent=2))
    check(all(r["passed"] for r in result), "One or more numerical refinements failed")


if __name__ == "__main__":
    main()
