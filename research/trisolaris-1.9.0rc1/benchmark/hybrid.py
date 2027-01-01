"""Search a custom rectangle at one resolution with both event detectors.

The time-limited experiment uses three_search.py. This offline tool uses the
same scan, selection, pairing and finalizer. Each tile commits independently.
Only resume directories you trust and use only one writer per directory.
"""

import argparse
import hashlib
import json
import math
import os
import platform
import sys
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal as D
from fractions import Fraction
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from methods import BUILD, attempt, engine
from race import inside, key, match, proposals, stencil
from score import check
from three_search import merge, scan


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def axis(lo, hi, level):
    scale = Fraction(1 << level, 3)
    return range(math.floor(Fraction(lo) * scale) + 1, math.ceil(Fraction(hi) * scale))


def bounds(values):
    x0, x1, y0, y1 = map(D, values)
    check(
        all(v.is_finite() and (not v or -100 <= v.adjusted() <= 0) for v in (x0, x1, y0, y1))
        and 0 <= x0 < x1 <= 1
        and 0 <= y0 < y1 <= 1,
        "Expected two increasing bounds in [0,1] for each axis",
    )
    return x0, x1, y0, y1


def contains(box, x, y):
    x0, x1, y0, y1 = box
    return x0 < x < x1 and y0 < y < y1


def tiles(box, level):
    x0, x1, y0, y1 = box
    xs = axis(x0, x1, level)
    ys = axis(y0, y1, level)
    if not xs or not ys:
        return

    def parts(r):
        return range((r.start - 1) // 8, (r.stop - 2) // 8 + 1)

    def points(r, k):
        return range(max(r.start, 8 * k + 1), min(r.stop, 8 * k + 9))

    blocks = (
        (i, j)
        for i in parts(xs)
        for j in parts(ys)
        if inside(max(8 * i + 1, xs.start), max(8 * j + 1, ys.start), level)
    )
    for i, j in sorted(blocks, key=lambda p: key((level, *p))):
        yield [(u, v) for u in points(xs, i) for v in points(ys, j) if inside(u, v, level)]


def select(points, grid, level):
    # The legacy selector expects all neighbours. Outside the requested
    # rectangle they have no candidate events and contribute no minima.
    context = {p for i, j in points for p in stencil(i, j, level)}
    peaks = {p: grid.get(p, {"events": []}) for p in context}
    minima = {p: {"events": cell.get("valley", [])} for p, cell in peaks.items()}
    return merge(
        proposals(points, peaks, level, "trisolaris"), proposals(points, minima, level, "sofia")
    )


def retry_plan(group, counters, adaptive):
    """Freeze each tile's retry decisions before invoking any worker."""
    dry = adaptive and counters["dry"] >= 8
    slots = counters["paired"]
    result = []
    for p in group:
        allow = True
        if "fallback" in p:
            allow = not dry or slots % 8 == 0
            slots += 1
        result.append(allow)
    return result


def solve(item, box, retry=True):
    def one(p):
        result = attempt(p)
        if result["status"] == "pass":
            r = result["root"]
            if not contains(box, D(r["vx"]), D(r["vy"])):
                return dict(status="reject", reason="outside_region")
        return result

    first = one(item)
    if first["status"] == "pass" or "fallback" not in item:
        return dict(route=item["peak"], **first)
    if not retry:
        return dict(route=item["peak"], fallback_deferred=True, **first)
    return dict(first_rejection=first["reason"], route=0, **one(item["fallback"]))


def encode(obj):
    return json.dumps(obj, allow_nan=False, separators=(",", ":"), sort_keys=True)


def atomic(path, lines):
    temp = path.with_suffix(".part")
    with temp.open("w") as f:
        for row in lines:
            f.write(encode(row) + "\n")
        f.flush()
        os.fsync(f.fileno())
    temp.replace(path)


def save_tile(path, data):
    body = encode(data).encode()
    atomic(path, [dict(sha256=hashlib.sha256(body).hexdigest(), data=data)])


def load_tile(path, expected, index):
    record = json.loads(path.read_bytes())
    data = record["data"]
    check(
        hashlib.sha256(encode(data).encode()).hexdigest() == record["sha256"],
        "Changed tile content",
    )
    check(data["index"] == index and data["manifest"] == expected, "Foreign or reordered tile")
    return data


def search(out, box, level, workers, limit, resume, adaptive=False):
    check(
        4 <= level <= 14 and 1 <= workers <= 32 and (limit is None or limit > 0),
        "Invalid grid, workers or tile count",
    )
    check(next(tiles(box, level), None), "No physical grid sites in the requested rectangle")
    for bits in (128, 256):
        engine(bits)
    here = Path(__file__).resolve().parent
    config = dict(
        bounds=list(map(str, box)),
        level=level,
        format=2,
        adaptive=adaptive,
        python=platform.python_version(),
        numpy=np.__version__,
        sources={
            name: digest(here / name)
            for name in (
                "hybrid.py",
                "three_search.py",
                "methods.py",
                "race.py",
                "high.hpp",
                "flow.cpp",
            )
        },
        kernels={str(b): digest(BUILD / f"flow{b}.so") for b in (128, 256)},
    )
    manifest = out / "manifest.json"
    if resume:
        check(
            json.loads(manifest.read_bytes()) == config, "Changed grid, environment or solver"
        )
    else:
        out.mkdir()
        atomic(manifest, [config])
        (out / "tiles").mkdir()
    tag = digest(manifest)
    grid, roots = {}, []
    existing = sorted((out / "tiles").glob("*.json"))
    check(
        all(f.name == f"{i:07d}.json" for i, f in enumerate(existing)),
        "Noncontiguous checkpoint",
    )
    counts = dict(tiles=0, proposals=0, paired=0, fallbacks=0, passes=0, failures=0)
    complete = True
    counts.update(dry=0, deferred=0, fallback_passes=0)
    deferred = []
    with ThreadPoolExecutor(workers) as pool:
        for i, points in enumerate(tiles(box, level)):
            if limit is not None and i >= len(existing) + limit:
                complete = False
                break
            path = out / "tiles" / f"{i:07d}.json"
            need = sorted(
                {
                    p
                    for u, v in points
                    for p in stencil(u, v, level)
                    if p not in grid and contains(box, p[0] * 3 / 2**level, p[1] * 3 / 2**level)
                }
            )
            if i < len(existing):
                data = load_tile(path, tag, i)
                cells = data["cells"]
                check([(c["i"], c["j"]) for c in cells] == need, "Changed scan order")
            else:
                cells = list(pool.map(scan, [(u, v, level, "hybrid") for u, v in need]))
            for c in cells:
                grid[c["i"], c["j"]] = c
                counts["failures"] += int("error" in c)
            group = select(points, grid, level)
            plan = retry_plan(group, counts, adaptive)
            if i < len(existing):
                check(
                    data["queue"] == group and data["retry"] == plan,
                    "Reconstructed proposals differ",
                )
                outcomes = data["outcomes"]
            else:
                outcomes = list(pool.map(lambda p, allow: solve(p, box, allow), group, plan))
                save_tile(
                    path,
                    dict(
                        index=i,
                        manifest=tag,
                        cells=cells,
                        queue=group,
                        retry=plan,
                        outcomes=outcomes,
                    ),
                )
            for p, r, allow in zip(group, outcomes, plan, strict=True):
                expected = "fallback" in p and not allow and r["status"] == "reject"
                check(expected == r.get("fallback_deferred", False), "Deferred flag mismatch")
                if expected:
                    deferred.append(
                        dict(proposal=p["fallback"], primary_reason=r["reason"], tile=i)
                    )
                    counts["deferred"] += 1
                if "first_rejection" in r:
                    check(
                        allow and "fallback" in p and r["route"] == 0, "Invalid fallback record"
                    )
                    counts["dry"] = 0 if r["status"] == "pass" else counts["dry"] + 1
                    counts["fallback_passes"] += int(r["status"] == "pass")
                counts["paired"] += int("fallback" in p)
                counts["fallbacks"] += int("first_rejection" in r)
                if r["status"] == "pass":
                    counts["passes"] += 1
                    if not any(match(r["root"], w) for w in roots):
                        roots.append(r["root"])
            counts["tiles"] += 1
            counts["proposals"] += len(group)
    check(counts["tiles"] >= len(existing), "Extra checkpoint files")
    atomic(out / "seeds.jsonl", ({k: r[k] for k in ("vx", "vy", "T", "T_star")} for r in roots))
    if adaptive:
        atomic(out / "deferred.jsonl", deferred)
    summary = dict(
        **counts,
        sites=len(grid),
        distinct=len(roots),
        complete=complete,
        new_tiles=counts["tiles"] - len(existing),
        status="numerical",
    )
    atomic(out / "summary.json", [summary])
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="Plato machine (by Konstantin Maltsev). AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2",
    )
    parser.add_argument(
        "--bounds", nargs=4, metavar=("VX0", "VX1", "VY0", "VY1"), default=("0", "1", "0", "1")
    )
    parser.add_argument("--level", type=int, default=6)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--tiles", type=int, help="Maximum number of new complete tiles")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument(
        "--adaptive",
        action="store_true",
        help="Sample one paired retry in eight after a dry run. Save deferred proposals.",
    )
    parser.add_argument("-o", "--output", type=Path, required=True)
    arg = parser.parse_args()
    try:
        print(
            encode(
                search(
                    arg.output,
                    bounds(arg.bounds),
                    arg.level,
                    arg.workers,
                    arg.tiles,
                    arg.resume,
                    arg.adaptive,
                )
            )
        )
    except (OSError, ValueError, ArithmeticError, KeyError) as exc:
        sys.exit(f"Search stopped: {exc}")
