"""One isolated, catalogue-free search. The parent controls elapsed time."""

import argparse
import hashlib
import json
import math
import os
import signal
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from methods import THRESHOLD, attempt, engine, scan


def key(obj):
    return hashlib.sha256(("Euler120-v1/" + "/".join(map(str, obj))).encode()).digest()


def inside(i, j, level):
    return min(i, j) > 0 and 54 * (i * i + j * j) < 5 * (1 << (2 * level))


def tiles(level):
    # Use the whole positive, negative-energy sector. The order is deterministic
    # but spatially dispersed so a time limit does not prefer an axis.
    stop = math.ceil(2**level / 3)
    groups = {}
    for i in range(1, stop):
        for j in range(1, stop):
            if not inside(i, j, level):
                break
            groups.setdefault(((i - 1) // 8, (j - 1) // 8), []).append((i, j))
    for part in sorted(groups, key=lambda ab: key((level, *ab))):
        yield groups[part]


def stencil(i, j, level):
    for u in range(i - 1, i + 2):
        for v in range(j - 1, j + 2):
            if inside(u, v, level):
                yield u, v


def proposals(points, grid, level, method):
    step = 3 / 2**level
    for i, j in points:
        events = grid[i, j]["events"]
        for branch, (t, speed) in enumerate(events):
            if speed > THRESHOLD or t <= 1:
                continue

            def score(u, v):
                a = grid[u, v]["events"]
                return a[branch][1] if branch < len(a) else math.inf

            if any((score(u, v), u, v) < (speed, i, j) for u, v in stencil(i, j, level)):
                continue
            yield dict(
                x=i * step,
                y=j * step,
                time=t,
                level=level,
                i=i,
                j=j,
                speed=speed,
                peak=branch + 1 if method == "trisolaris" else 0,
            )


def match(a, b):
    return (
        abs(float(a["T_star"]) / float(b["T_star"]) - 1) < 1e-10
        and max(abs(float(x) - float(y)) for x, y in zip(a["sides"], b["sides"])) < 1e-10
    )


def run(method, pool, emit):
    previous = {}
    roots = []
    tried = set()
    for level in range(6, 15):
        grid = {(2 * i, 2 * j): a for (i, j), a in previous.items()}
        for tile, points in enumerate(tiles(level)):
            needed = sorted(
                {
                    (u, v)
                    for i, j in points
                    for u, v in stencil(i, j, level)
                    if (u, v) not in grid
                }
            )
            for result in pool.map(scan, [(i, j, level, method) for i, j in needed]):
                grid[result["i"], result["j"]] = result
                emit("cell", result)
            batch = sorted(proposals(points, grid, level, method), key=lambda p: p["speed"])
            items = []
            for p in batch:
                ident = p["x"], p["y"], p["peak"]
                if ident not in tried:
                    tried.add(ident)
                    items.append(p)
            emit("tile", dict(level=level, tile=tile, points=len(points), selected=items))
            for p, r in zip(items, pool.map(attempt, items), strict=True):
                if r["status"] == "pass":
                    duplicate = next(
                        (i for i, w in enumerate(roots) if match(w, r["root"])), None
                    )
                    if duplicate is None:
                        roots.append(r["root"])
                    else:
                        r["duplicate_of"] = duplicate
                emit("result", dict(proposal=p, **r))
        emit("complete_level", dict(level=level, size=len(grid), distinct=len(roots)))
        previous = grid
    emit("exhausted", {})


def main(runner=run, choices=("trisolaris", "sofia")):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("method", choices=choices)
    ap.add_argument("out", type=Path)
    ap.add_argument("workers", type=int)
    args = ap.parse_args()
    engine(128)
    engine(256)
    with (
        args.out.open("x", encoding="utf-8", buffering=1) as stream,
        ThreadPoolExecutor(args.workers) as pool,
    ):

        def emit(kind, data):
            record = dict(
                kind=kind, data=data, cpu_ns=time.process_time_ns(), wall_ns=time.monotonic_ns()
            )
            stream.write(json.dumps(record, allow_nan=False, separators=(",", ":")) + "\n")

        pool.submit(lambda: None).result()
        emit("ready", dict(method=args.method, workers=args.workers))
        os.kill(os.getpid(), signal.SIGSTOP)
        runner(args.method, pool, emit)
        os.kill(os.getpid(), signal.SIGSTOP)


if __name__ == "__main__":
    main()
