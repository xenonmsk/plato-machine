"""Matched Euler velocity searches on a fresh strip. No reference data input."""

import math
from decimal import Decimal as D

import numpy as np
from methods import THRESHOLD, TRUST, Rejected, call, correct, final, horizon, require
from race import key, match

ARMS = ("sofia", "trisolaris", "hybrid")
X0, X1, Y0, Y1 = (150 / 256, 156 / 256, 54 / 256, 171 / 256)


def region(x, y, pad=0):
    return X0 - pad < x < X1 + pad and Y0 - pad < y < Y1 + pad


def tiles(level):
    scale = 1 << (level - 8)
    groups = {}
    for i in range(50 * scale + 1, 52 * scale):
        for j in range(18 * scale + 1, 57 * scale):
            groups.setdefault(((i - 1) // 8, (j - 1) // 8), []).append((i, j))
    for part in sorted(groups, key=lambda ab: key((level, *ab))):
        yield groups[part]


def stencil(i, j, level):
    h = 3 / 2**level
    for u in range(i - 1, i + 2):
        for v in range(j - 1, j + 2):
            if region(u * h, v * h):
                yield u, v


def scan(item):
    i, j, level, arm = item
    h = 3 / 2**level
    x, y = i * h, j * h
    row = dict(i=i, j=j, level=level, events=[])
    if arm == "hybrid":
        row["valley"] = []
    try:
        mode = {"sofia": 0, "trisolaris": 1, "hybrid": 4}[arm]
        n, clear, count, raw = call(x, y, horizon(x, y), mode)
        numbers = list(map(float, raw))
        require(all(math.isfinite(t) for t in numbers), "invalid_event")
        pairs = [[t, s] for t, s in zip(numbers[::2], numbers[1::2], strict=True)]
        if mode == 4:
            require(len(pairs) == count + 1, "missing_event")
            row["valley"] = [pairs.pop()]
        row.update(events=pairs, steps=n, clearance=clear)
    except Rejected as exc:
        row.update(error=str(exc))
    return row


def merge(peaks, valleys):
    """Keep distinct events. Near-coincident starts have a second correction route."""
    by_site = {}
    primary = [dict(p) for p in peaks]
    for p in primary:
        by_site.setdefault((p["i"], p["j"]), []).append(p)
    for s in valleys:
        nearby = by_site.get((s["i"], s["j"]), ())
        if nearby:
            p = min(nearby, key=lambda a: (abs(a["time"] - s["time"]), a["peak"]))
            if abs(p["time"] - s["time"]) <= 0.02 * s["time"]:
                p["fallback"] = s
                continue
        primary.append(s)
    return sorted(primary, key=lambda a: (a["speed"], a["i"], a["j"], a["peak"]))


def proposals(points, grid, level, arm, tried):
    h = 3 / 2**level
    peaks, valleys = [], []
    fields = ("events", "valley") if arm == "hybrid" else ("events",)
    for i, j in points:
        for field in fields:
            for k, (t, speed) in enumerate(grid[i, j][field]):
                if speed > THRESHOLD or t <= 1:
                    continue
                peak = 0 if arm == "sofia" or field == "valley" else k + 1
                ident = i * h, j * h, peak
                if ident in tried:
                    continue
                if any(
                    len(grid[u, v][field]) > k
                    and (grid[u, v][field][k][1], u, v) < (speed, i, j)
                    for u, v in stencil(i, j, level)
                ):
                    continue
                tried.add(ident)
                (peaks if peak else valleys).append(
                    dict(
                        x=i * h, y=j * h, time=t, level=level, i=i, j=j, speed=speed, peak=peak
                    )
                )
    return merge(peaks, valleys)


def solve(p):
    try:
        a, k = correct(p["x"], p["y"], p["time"], p["peak"])
        # At most ten polish changes with norm <1e-5 and two full changes
        # with norm <1e-30. The 2e-4 pad encloses every admissible correction.
        require(region(*a[:2], pad=2e-4), "outside_polish_reach")
        result = final(a)
        x, y = D(result["vx"]), D(result["vy"])
        require(region(x, y), "outside_region")
        distance = math.hypot(p["x"] - float(x), p["y"] - float(y))
        require(distance <= TRUST, "displacement")
        return dict(
            status="pass", iterations=k, distance=distance, root=result, route=p["peak"]
        )
    except (Rejected, np.linalg.LinAlgError, ArithmeticError) as exc:
        return dict(status="reject", reason=str(exc), route=p["peak"])


def attempt(item):
    first = solve(item)
    if first["status"] == "pass" or "fallback" not in item:
        return first
    return dict(first_rejection=first["reason"], **solve(item["fallback"]))


def run(method, pool, emit):
    previous = {}
    roots = []
    tried = set()
    for level in range(9, 15):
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
            items = proposals(points, grid, level, method, tried)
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


if __name__ == "__main__":
    from race import main

    main(run, ARMS)
