"""Time two or three nonoverlapping searches with an external monotonic clock."""

import argparse
import hashlib
import json
import os
import platform
import re
import signal
import subprocess
import sys
import time
from pathlib import Path

BASE = Path(__file__).resolve().parent
ARMS = ("sofia", "trisolaris")
NANO = 10**9


def charge():
    if sys.platform != "darwin":
        return ""
    state = subprocess.check_output(["pmset", "-g", "batt"], text=True).strip()
    return re.sub(r"id=\d+", "id=redacted", state)


def cpu_seconds(pid):
    """Read process CPU, including worker threads, only at stopped boundaries."""
    text = subprocess.check_output(["ps", "-p", str(pid), "-o", "time="], text=True).strip()
    parts = text.split(":")
    total = 0.0
    for part in parts:
        total = 60 * total + float(part)
    return total


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("dest", type=Path)
    ap.add_argument("--workers", type=int, default=1, choices=range(1, 9))
    ap.add_argument("--background", action="store_true")
    ap.add_argument("--three", action="store_true", help="Use the three-way strip protocol")
    ap.add_argument("--rounds", type=int)
    ap.add_argument("--seconds", type=int, default=30)
    args = ap.parse_args()
    arms = (*ARMS, "hybrid") if args.three else ARMS
    order = (
        tuple("abc".index(c) for c in "".join(("abc", "bca", "cab", "cba", "bac", "acb")))
        if args.three
        else (0, 1, 1, 0)
    )
    if args.rounds is None:
        args.rounds = 5 if args.three else 15
    if min(args.rounds, args.seconds) <= 0:
        ap.error("A positive number of rounds and seconds is required")
    folder = args.dest.resolve()
    folder.mkdir()
    env = os.environ.copy()
    for n in (
        "OMP_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
    ):
        env[n] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env.pop("PYTHONPATH", None)
    names = [
        "methods.py",
        "clocked.py",
        "race.py",
        "flow.cpp",
        "high.hpp",
        "build.sh",
        "PROTOCOL.md",
        "build/flow128.so",
        "build/flow256.so",
    ]
    if args.three:
        names.extend(("three_search.py", "THREE.md"))
    plan = dict(
        arms=arms,
        workers=args.workers,
        background=args.background,
        seconds=args.seconds,
        rounds=args.rounds,
        system=platform.platform(),
        machine=platform.machine(),
        python=platform.python_version(),
        files={n: sha(BASE / n) for n in names},
        power=charge(),
        start=time.time(),
    )
    (folder / "config.json").write_text(json.dumps(plan, indent=2) + "\n")
    procs = []
    baseline = []
    target = order.count(0) * args.seconds * args.rounds * NANO
    totals = [0] * len(arms)
    try:
        for i, name in enumerate(arms):
            cmd = [
                sys.executable,
                str(BASE / ("three_search.py" if args.three else "race.py")),
                name,
                str(folder / (name + ".jsonl")),
                str(args.workers),
            ]
            if args.background:
                cmd = ["taskpolicy", "-b", *cmd]
            with (folder / (name + ".log")).open("x") as output:
                proc = subprocess.Popen(cmd, env=env, stdout=output, stderr=output, cwd=folder)
            procs.append(proc)
            _, status = os.waitpid(proc.pid, os.WUNTRACED)
            if not os.WIFSTOPPED(status):
                raise RuntimeError("Startup failed: " + name)
            baseline.append(cpu_seconds(proc.pid))
        with (folder / "slots.jsonl").open("x", buffering=1) as log:
            for k in range(args.rounds * len(order)):
                i = order[k % len(order)]
                duration = min(args.seconds * NANO, target - totals[i])
                if duration <= 0:
                    continue
                start = time.monotonic_ns()
                os.kill(procs[i].pid, signal.SIGCONT)
                end = start + duration
                while True:
                    left = end - time.monotonic_ns()
                    if left <= 0:
                        break
                    time.sleep(left / NANO)
                os.kill(procs[i].pid, signal.SIGSTOP)
                _, status = os.waitpid(procs[i].pid, os.WUNTRACED)
                finish = time.monotonic_ns()
                if not os.WIFSTOPPED(status):
                    raise RuntimeError("Worker exited: " + arms[i])
                totals[i] += finish - start
                state = charge()
                row = dict(
                    slot=k,
                    arm=arms[i],
                    start=start,
                    stop=finish,
                    elapsed_ns=totals[i],
                    cpu_s=round(cpu_seconds(procs[i].pid) - baseline[i], 6),
                    load_1m=os.getloadavg()[0],
                    timestamp=time.time(),
                    power=state,
                )
                log.write(json.dumps(row) + "\n")
                print(
                    k,
                    arms[i],
                    round(totals[i] / NANO, 3),
                    state.split("%")[0][-3:].strip(),
                    flush=True,
                )
                if "discharging" in state:
                    battery = int(re.search(r"(\d+)%", state)[1])
                    if battery <= 6 and k + 1 < args.rounds * len(order):
                        print("Low battery. Both processes paused.", flush=True)
                        while "discharging" in charge():
                            time.sleep(8)
        (folder / "finished.json").write_text(
            json.dumps(dict(totals=totals, target=target, end=time.time()))
        )
    finally:
        for p in procs:
            if p.poll() is None:
                p.kill()
            p.wait()


if __name__ == "__main__":
    main()
