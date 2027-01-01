"""Independent, read-only timing and coverage audit for a completed paired run.

Use python benchmark/analysis.py RUN [--seconds 890] [--cpu 770].
The unit of observation is a result logged in proposal order.
The default CPU cut is the smaller last logged CPU time. Optional slot
samples are shown separately because OS counters can be rounded. This program
rebuilds the grid and proposal schedule from the recorded events. It does
not integrate trajectories or establish the validity of a reported root.

Time cuts are sensitivity checks within a single run. They are correlated
and cannot serve as independent repetitions or yield confidence intervals.
See https://numbbo.github.io/coco-doc/perf-assessment/ on work and time and
https://kar.kent.ac.uk/33611/45/p63-kaliber.pdf on repeated measurements.

Plato machine (by Konstantin Maltsev). AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2
"""

import argparse
import hashlib
import json
import math
from bisect import bisect_left, bisect_right
from collections import Counter
from decimal import Decimal as D
from pathlib import Path

NANO = 10**9
ARMS = ("sofia", "trisolaris")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def _object(items):
    result = dict(items)
    require(len(items) == len(result), "Repeated JSON field")
    return result


def _bad(token):
    raise ValueError(f"Invalid JSON token {token}")


def parse(raw):
    return json.loads(raw, object_pairs_hook=_object, parse_constant=_bad)


def integer(n):
    return type(n) is int and n >= 0


def number(n):
    return type(n) in (int, float) and math.isfinite(n)


def power(row):
    text = row.get("power", "")
    if "AC Power" in text:
        return "ac"
    if "Battery Power" in text:
        return "battery"
    return "unknown"


def schedule(config, slots, finished):
    """Validate ABBA order, monotonic elapsed time and total budget."""
    seconds, rounds, workers = (config[k] for k in ("seconds", "rounds", "workers"))
    require(all(integer(v) and v for v in (seconds, rounds, workers)), "Nonpositive design")
    target = seconds * rounds * 2 * NANO
    require(len(slots) == 4 * rounds and finished["target"] == target, "Incomplete schedule")
    totals = {k: 0 for k in ARMS}
    counters = {k: [] for k in ARMS}
    previous = overrun = 0
    for k, s in enumerate(slots):
        arm = ARMS[(0, 1, 1, 0)[k % 4]]
        require(s["arm"] == arm and s["slot"] == k, "Unexpected slot sequence")
        a, b = s["start"], s["stop"]
        require(integer(a) and integer(b) and previous <= a < b, "Overlapping or invalid slots")
        expected = min(seconds * NANO, target - totals[arm])
        require(expected > 0 and b - a >= expected, "Slot ended too early")
        overrun = max(overrun, b - a - expected)
        totals[arm] += b - a
        require(totals[arm] == s["elapsed_ns"], "Incorrect slot total")
        previous = b
        if s.get("cpu_s") is not None:
            c = s["cpu_s"]
            require(
                number(c) and c >= 0 and (not counters[arm] or counters[arm][-1] <= c),
                "Nonmonotonic stopped-process CPU counter",
            )
            counters[arm].append(c)
    require(
        min(totals.values()) >= target and list(totals.values()) == finished["totals"],
        "Final totals disagree",
    )
    stats = dict(
        max_slot_overrun_s=overrun / NANO,
        allocated_s={k: v / NANO for k, v in totals.items()},
        power_samples=dict(Counter(power(s) for s in [config, *slots])),
        stopped_cpu_s={k: v[-1] if len(v) == 2 * rounds else None for k, v in counters.items()},
        cpu_samples={k: len(v) for k, v in counters.items()},
    )
    return target, stats


def tiles(level):
    """Reconstruct the ordered 8 by 8 tile sequence without numerical kernels."""

    def inside(i, j):
        return min(i, j) > 0 and 54 * (i * i + j * j) < 5 * 4**level

    def rank(ij):
        i, j = ij
        return hashlib.sha256(f"Euler120-v1/{level}/{i}/{j}".encode()).digest()

    extent = range((2**level + 23) // 24)
    ordered = sorted(
        ((i, j) for i in extent for j in extent if inside(8 * i + 1, 8 * j + 1)), key=rank
    )
    for a, b in ordered:
        points = [
            (i, j)
            for i in range(8 * a + 1, 8 * a + 9)
            for j in range(8 * b + 1, 8 * b + 9)
            if inside(i, j)
        ]
        context = {
            (x + di, y + dj)
            for x, y in points
            for di in (-1, 0, 1)
            for dj in (-1, 0, 1)
            if inside(x + di, y + dj)
        }
        yield points, context


def stream(arm):
    """Send this coroutine one data object per event to check the full schedule."""
    grid = {}
    tried = set()
    for level in range(6, 15):
        grid = {(2 * i, 2 * j): v for (i, j), v in grid.items()}
        h = 3 / 2**level
        for index, (points, context) in enumerate(tiles(level)):
            for p in sorted(context - grid.keys()):
                d = yield "cell"
                require((d["i"], d["j"]) == p and d["level"] == level, "Unexpected grid cell")
                events = d["events"]
                require(
                    isinstance(events, list)
                    and all(number(t) and number(v) and t > 0 and v >= 0 for t, v in events),
                    "Invalid sampled event",
                )
                require(
                    ("error" in d and not events)
                    or ("error" not in d and integer(d["steps"]) and d["steps"] > 0),
                    "Invalid grid outcome",
                )
                require(
                    arm != "sofia" or len(events) <= 1, "Multiple minima in one baseline record"
                )
                grid[p] = events
            candidates = []
            for i, j in points:
                neighbours = [p for p in context if max(abs(p[0] - i), abs(p[1] - j)) <= 1]
                for k, (time, speed) in enumerate(grid[i, j]):
                    if speed > 0.35 or time <= 1:
                        continue
                    smallest = min((grid[p][k][1], p) for p in neighbours if k < len(grid[p]))
                    if smallest != (speed, (i, j)):
                        continue
                    peak = 0 if arm == "sofia" else k + 1
                    key = (i * h, j * h, peak)
                    if key in tried:
                        continue
                    tried.add(key)
                    candidates.append(
                        dict(
                            i=i,
                            j=j,
                            level=level,
                            x=i * h,
                            y=j * h,
                            peak=peak,
                            time=time,
                            speed=speed,
                        )
                    )
            candidates.sort(key=lambda r: r["speed"])
            d = yield "tile"
            require(
                (d["level"], d["tile"], d["points"]) == (level, index, len(points)),
                "Tile mismatch",
            )
            require(d["selected"] == candidates, "Unexpected proposals or order")
            for p in candidates:
                d = yield "result"
                require(d["proposal"] == p, "Result attached to wrong proposal")
        d = yield "complete_level"
        require(d["level"] == level and d["size"] == len(grid), "Incorrect completed level")
    yield "exhausted"


def root_fields(root, proposal):
    x, y, T, ts, brake, closure = (
        D(root[k]) for k in ("vx", "vy", "T", "T_star", "brake", "closure")
    )
    a, b = map(D, root["sides"])
    require(all(v.is_finite() for v in (x, y, T, ts, brake, closure, a, b)), "Nonfinite root")
    e = D("2.5") - 3 * (x * x + y * y)
    require(x > 0 and y > 0 and e > 0 and T > 4 and 0 < ts < 120, "Root outside search domain")
    require(abs(T * e * e.sqrt() / ts - 1) < D("1e-15"), "Invariant period inconsistent")
    require(0 <= brake < D("1e-32") and 0 <= closure < D("1e-18"), "Residual gate failed")
    require(0 < a <= b <= 1 and a + b > 1, "Impossible normalized triangle")
    require(
        math.hypot(float(x) - proposal["x"], float(y) - proposal["y"]) <= 0.06,
        "Excess displacement",
    )
    require(number(root["minimum"]) and root["minimum"] > 1e-9, "Small sampled clearance")
    return ts, a, b


def match(one, two, epsilon):
    t, a, b = one
    u, c, d = two
    return abs(t / u - 1) < epsilon and max(abs(a - c), abs(b - d)) < epsilon


def trace(arm, path, slots, config, target):
    windows = [s for s in slots if s["arm"] == arm]
    stops = [s["stop"] for s in windows]
    stream_check = stream(arm)
    next_kind = next(stream_check)
    pending = 0
    tail = after = 0
    roots = []
    snapshots = []
    counts = Counter()
    cells = []
    decisions = []
    closed = []
    previous_cpu = previous_wall = 0
    with path.open("rb") as f:
        ready = parse(next(f, b""))
        require(
            ready["kind"] == "ready"
            and ready["data"]["method"] == arm
            and ready["data"]["workers"] == config["workers"]
            and ready["wall_ns"] <= windows[0]["start"],
            "Wrong worker identity or start time",
        )
        for line in f:
            if not line.endswith(b"\n"):
                tail = len(line)
                break
            raw = parse(line)
            kind, data = raw["kind"], raw["data"]
            wall = raw["wall_ns"]
            cpu = raw["cpu_ns"] - ready["cpu_ns"]
            require(
                integer(wall)
                and integer(cpu)
                and previous_cpu <= cpu
                and previous_wall <= wall,
                "Nonmonotonic worker event",
            )
            previous_cpu, previous_wall = cpu, wall
            w = bisect_left(stops, wall)
            require(w < len(stops) and windows[w]["start"] <= wall, "Event outside active time")
            elapsed = windows[w]["elapsed_ns"] - (stops[w] - wall)
            if elapsed > target:
                after += 1
                continue
            require(kind == next_kind, f"Expected {next_kind}, got {kind}")
            if kind == "exhausted":
                next_kind = None
            else:
                next_kind = stream_check.send(data)
            if kind == "cell":
                counts["sites"] += 1
                counts["grid_failures"] += int("error" in data)
                counts["recorded_steps"] += data.get("steps", 0)
                cells.append((data["level"], data["i"], data["j"]))
            if kind == "tile":
                counts["centres"] += data["points"]
                pending = len(data["selected"])
            if kind == "result":
                counts["attempts"] += 1
                pending -= 1
                require(data["status"] in ("pass", "reject"), "Unknown outcome")
                if data["status"] == "pass":
                    r = root_fields(data["root"], data["proposal"])
                    decisions.append(r)
                    index = next(
                        (j for j, z in enumerate(roots) if match(r, z, D("1e-10"))), None
                    )
                    require(index == data.get("duplicate_of"), "Inconsistent root grouping")
                    if index is None:
                        roots.append(r)
                    counts["passes"] += 1
            if kind == "complete_level":
                require(data["distinct"] == len(roots), "Completed level root count mismatch")
            if kind in ("tile", "result") and not pending:
                counts["tiles"] += 1
                closed.append(len(snapshots) + 1)
            snapshots.append(
                (elapsed, cpu, dict(**counts, pending=pending, distinct=len(roots)))
            )
    return dict(
        rows=snapshots,
        cells=cells,
        tiles=closed,
        roots=roots,
        passes=decisions,
        excluded_bytes=tail,
        after_budget=after,
    )


def summarize(t, at):
    fields = (
        "sites",
        "centres",
        "recorded_steps",
        "grid_failures",
        "tiles",
        "attempts",
        "pending",
        "passes",
        "distinct",
    )
    wall, cpu, counts = t["rows"][at - 1] if at else (0, 0, {})
    return dict(
        last_event_s=wall / NANO,
        through_event_cpu_s=cpu / NANO,
        **{k: counts.get(k, 0) for k in fields},
    )


def cut(traces, index, limit):
    return {
        name: summarize(t, bisect_right([row[index] for row in t["rows"]], limit))
        for name, t in traces.items()
    }


def evaluate(folder, seconds=(), cpu=()):
    folder = Path(folder)

    def read(name):
        return parse((folder / name).read_bytes())

    config = read("config.json")
    slots = [parse(line) for line in (folder / "slots.jsonl").read_bytes().splitlines()]
    require(
        (folder / "finished.json").is_file(), "Incomplete or excluded run. No paired score."
    )
    target, timing = schedule(config, slots, read("finished.json"))
    arms = {a: trace(a, folder / f"{a}.jsonl", slots, config, target) for a in ARMS}
    first, second = arms.values()
    n = min(len(a["cells"]) for a in arms.values())
    require(first["cells"][:n] == second["cells"][:n], "Grid order changed between arms")
    m = min(len(a["tiles"]) for a in arms.values())
    prefix = {name: summarize(a, a["tiles"][m - 1] if m else 0) for name, a in arms.items()}
    cpu_budget = min((a["rows"][-1][1] if a["rows"] else 0) for a in arms.values())
    goals = {0, target * 95 // 100, target * 99 // 100, max(0, target - 10 * NANO), target}
    goals.update(range(60 * NANO, target, 60 * NANO))
    for sec in seconds:
        require(0 <= sec <= target / NANO, "Requested cut outside elapsed budget")
        goals.add(round(sec * NANO))
    budgets = {cpu_budget}
    measured = min(
        max(
            round((timing["stopped_cpu_s"][name] or 0) * NANO),
            t["rows"][-1][1] if t["rows"] else 0,
        )
        for name, t in arms.items()
    )
    if measured > cpu_budget:
        budgets.add(measured)
    for sec in cpu:
        require(0 <= sec <= measured / NANO, "Cannot support that CPU cut from both logs")
        budgets.add(round(sec * NANO))
    grouping = {}
    for tolerance in ("1e-12", "1e-10", "1e-8"):
        eps = D(tolerance)
        distinct = {}
        for name, t in arms.items():
            group = []
            for item in t["passes"]:
                if not any(match(item, r, eps) for r in group):
                    group.append(item)
            distinct[name] = group
        grouping[tolerance] = dict(
            **{name: len(group) for name, group in distinct.items()},
            shared=sum(
                any(match(r, z, eps) for z in distinct[ARMS[1]]) for r in distinct[ARMS[0]]
            ),
        )
    return dict(
        scope="logged numerical outcomes only",
        target_s=target / NANO,
        clock=timing,
        shared_scan_prefix=n,
        common_completed_tiles=m,
        matched_tiles=prefix,
        exclusions={
            name: dict(unterminated_bytes=t["excluded_bytes"], after_budget=t["after_budget"])
            for name, t in arms.items()
        },
        matches_by_tolerance=grouping,
        cpu_through_common_last_event_s=cpu_budget / NANO,
        discoveries={
            name: [
                dict(elapsed_s=t["rows"][i][0] / NANO, cpu_s=t["rows"][i][1] / NANO)
                for i, row in enumerate(t["rows"])
                if row[2]["distinct"] > (t["rows"][i - 1][2]["distinct"] if i else 0)
            ]
            for name, t in arms.items()
        },
        by_elapsed_s=[dict(cut_s=goal / NANO, **cut(arms, 0, goal)) for goal in sorted(goals)],
        by_cpu_s=[dict(cut_s=goal / NANO, **cut(arms, 1, goal)) for goal in sorted(budgets)],
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder", type=Path)
    ap.add_argument("--seconds", action="append", default=[], type=float)
    ap.add_argument("--cpu", action="append", default=[], type=float)
    args = ap.parse_args()
    try:
        print(
            json.dumps(evaluate(args.folder, args.seconds, args.cpu), indent=2, allow_nan=False)
        )
    except (ValueError, OSError, ArithmeticError, KeyError, TypeError, IndexError) as exc:
        raise SystemExit(f"Timing audit failed: {exc}") from exc
