"""Search an entire specified grid independently of the 15-minute comparison.

The mixed mode screens and corrects in binary64. All retained roots go
through the same high precision Newton and full-period tests as the race.
"""

from __future__ import annotations

import argparse
import ctypes
import functools
import hashlib
import json
import math
import os
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from methods import TRUST, Rejected, correct, engine, final, horizon, inside, require, scan
from race import match, proposals, stencil, tiles

from trisolaris import bootstrap
from trisolaris._native import _compile

CREDIT = "AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2"


@functools.lru_cache(maxsize=1)
def library():
    fn = _compile("_screen.cpp", includes=("_flight.cpp",)).screen
    fn.argtypes = [ctypes.c_double] * 3 + [ctypes.c_int, ctypes.c_void_p]
    fn.restype = ctypes.c_int
    return fn


def events(x, y, limit=128):
    require(inside(x, y), "outside")
    out = np.zeros((limit, 2), float)
    steps = library()(x, y, horizon(x, y), limit, out.ctypes.data)
    require(steps >= 0 and np.isfinite(out).all(), "screen_failed")
    return out[out[:, 0] > 0], steps


def scout(item):
    i, j, level, method = item
    try:
        h = 3 / 2**level
        rows, n = events(i * h, j * h)
        return dict(i=i, j=j, level=level, events=rows.tolist(), steps=n)
    except Rejected as exc:
        return dict(i=i, j=j, level=level, events=[], error=str(exc))


def mixed_correct(p):
    """Reject expensive false trials using a state-only line search."""
    x, y, peak = p["x"], p["y"], p["peak"]
    origin = np.array([x, y])
    a = origin.copy()
    for iteration in range(17):
        require(inside(*a), "outside")
        rows, why = bootstrap._events(a, horizon(*a), peak)
        require(len(rows) == peak, why or "lost_section")
        info = {}
        norm, size, step = bootstrap._linearize(a, rows[-1], info)
        if norm < 1e-8 and size < 1e-8:
            return np.array([*a, info["time"]]), iteration
        if size > 0.02:
            step *= 0.02 / size
        for n in range(7):
            fraction = 2.0 ** (-n)
            trial = a - step * fraction
            if np.linalg.norm(trial - origin) > TRUST:
                continue
            try:
                stops, _ = events(*trial, peak)
            except Rejected:
                continue
            if len(stops) < peak:
                continue
            if (
                stops[-1, 0] > 1
                and stops[-1, 1] / math.sqrt(bootstrap._scale(trial))
                < (1 - 1e-4 * fraction) * norm
            ):
                a = trial
                break
        else:
            raise Rejected("no_descent")
    raise Rejected("iteration_limit")


def candidate(task):
    mode, p = task
    try:
        if mode == "mixed":
            a, iterations = mixed_correct(p)
        else:
            a, iterations = correct(p["x"], p["y"], p["time"], p["peak"])
        return dict(proposal=p, iterations=iterations, point=a.tolist())
    except (ArithmeticError, ValueError, Rejected, np.linalg.LinAlgError) as exc:
        return dict(proposal=p, reason=str(exc))


def validate(c):
    try:
        root = final(c["point"])
        p = c["proposal"]
        require(
            math.hypot(p["x"] - float(root["vx"]), p["y"] - float(root["vy"])) <= TRUST,
            "displacement",
        )
        return dict(**c, root=root)
    except (ArithmeticError, ValueError, Rejected, np.linalg.LinAlgError) as exc:
        return dict(**c, reason=str(exc))


def run(args):
    require(args.tiles is None or args.tiles > 0, "Tile limit must be positive")
    method = "sofia" if args.mode == "sofia" else "trisolaris"
    require(4 <= args.level <= 14 and 1 <= args.workers <= 32, "Invalid level or workers")
    if args.mode == "mixed":
        library()
        bootstrap._kernel(False)
    engine(128)
    engine(256)
    args.output.mkdir()
    paths = [
        Path(__file__).parent / f for f in ("sweep.py", "race.py", "methods.py", "flow.cpp")
    ]
    source = Path(bootstrap.__file__).parent
    paths.extend(
        source / f
        for f in ("bootstrap.py", "_native.py", "_flight.cpp", "_screen.cpp", "_maxima.cpp")
    )
    manifest = dict(
        mode=args.mode,
        workers=args.workers,
        level=args.level,
        tile_limit=args.tiles,
        sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
    )
    (args.output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    tic = time.monotonic()
    counts = Counter()
    timings = Counter()
    roots = []
    grid = {}
    scan_worker = scout if args.mode == "mixed" else scan
    with (
        (args.output / "log.jsonl").open("x") as log,
        (args.output / "seeds.jsonl").open("x") as seeds,
        ThreadPoolExecutor(args.workers) as pool,
    ):
        for i, points in enumerate(tiles(args.level)):
            if args.tiles is not None and i >= args.tiles:
                break
            counts["completed_tiles"] += 1
            stage = time.monotonic()
            need = sorted(
                {
                    (a, b)
                    for c, d in points
                    for a, b in stencil(c, d, args.level)
                    if (a, b) not in grid
                }
            )
            for row in pool.map(scan_worker, [(a, b, args.level, method) for a, b in need]):
                grid[row["i"], row["j"]] = row
                counts["cells"] += 1
                counts["cell_failures"] += int("error" in row)
                counts["steps"] += row.get("steps", 0)
            group = sorted(
                proposals(points, grid, args.level, method), key=lambda r: r["speed"]
            )
            counts["proposals"] += len(group)
            timings["scan"] += time.monotonic() - stage
            stage = time.monotonic()
            successful = []
            for item in pool.map(candidate, [(args.mode, p) for p in group]):
                if "point" in item:
                    successful.append(item)
                else:
                    counts["newton_failed"] += 1
                    print(json.dumps(item), file=log)
            timings["correct"] += time.monotonic() - stage
            stage = time.monotonic()
            for outcome in pool.map(validate, successful):
                if "root" not in outcome:
                    counts["validation_failed"] += 1
                else:
                    root = outcome["root"]
                    if any(match(root, r) for r in roots):
                        counts["repeated"] += 1
                        outcome["repeated"] = True
                    else:
                        roots.append(root)
                        print(
                            json.dumps({k: root[k] for k in ("vx", "vy", "T", "T_star")}),
                            file=seeds,
                            flush=True,
                        )
                print(json.dumps(outcome, allow_nan=False), file=log)
            timings["validate"] += time.monotonic() - stage
            log.flush()
    return dict(
        **counts,
        timings_s=timings,
        distinct=len(roots),
        wall_s=time.monotonic() - tic,
        mode=args.mode,
        level=args.level,
        workers=args.workers,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    parser.add_argument("mode", choices=["sofia", "trisolaris", "mixed"])
    parser.add_argument("--level", type=int, default=6)
    parser.add_argument(
        "--tiles", type=int, help="Stop after a fixed number of complete tiles."
    )
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args()
    summary = run(args)
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    try:
        main()
    except (OSError, RuntimeError, ValueError, Rejected) as e:
        raise SystemExit(str(e)) from e
