"""Recount a completed three-way search from its logs.

Use python benchmark/three_audit.py RUN [--seconds S] [--cpu C].
Only complete lines in their assigned active windows are eligible. Resource
cuts are correlated observations of one run. The stopped-process clock is
rounded by the OS. The event clock ends at the last recorded proposal or
grid event and omits any subsequent work. Neither measures a second trial.

No scorer, search worker, catalogue or numerical kernel is loaded. Checks
of logged fields and selection cannot replace independent reintegration.

Plato machine (by Konstantin Maltsev). AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2
"""

import argparse
import hashlib
import json
from bisect import bisect_left
from collections import Counter
from decimal import Decimal as D
from decimal import localcontext
from itertools import combinations, product
from pathlib import Path

if __package__:
    from . import analysis as base
else:
    import analysis as base

require = base.require
NS = base.NANO
ARMS = ("sofia", "trisolaris", "hybrid")
ORDER = "".join(("abc", "bca", "cab", "cba", "bac", "acb"))
TARGET = 900 * NS
XMIN, XMAX, YMIN, YMAX = [D(n) / 256 for n in (150, 156, 54, 171)]


def schedule(config, slots, finished):
    """Check all six permutations, compensation for overruns and process clocks."""
    require(tuple(config["arms"]) == ARMS, "Unexpected methods")
    require(config["rounds"] == 5 and config["seconds"] == 30, "Wrong time design")
    require(base.integer(config["workers"]) and config["workers"], "Invalid worker count")
    require(len(slots) == 90 and finished["target"] == TARGET, "Incomplete schedule")
    used = {a: 0 for a in ARMS}
    previous = overrun = 0
    stop_cpu = {a: [] for a in ARMS}
    for k, slot in enumerate(slots):
        arm = ARMS[ord(ORDER[k % 18]) - ord("a")]
        require(slot["slot"] == k and slot["arm"] == arm, "Unexpected slot order")
        start, end = slot["start"], slot["stop"]
        require(
            base.integer(start) and base.integer(end) and previous <= start < end,
            "Overlapping or invalid time windows",
        )
        previous = end
        intended = min(30 * NS, TARGET - used[arm])
        require(0 < intended <= end - start, "Slot ended early or exceeded total budget")
        overrun = max(overrun, end - start - intended)
        used[arm] += end - start
        require(used[arm] == slot["elapsed_ns"], "Incorrect accumulated time")
        c = slot["cpu_s"]
        require(
            base.number(c) and c >= 0 and (not stop_cpu[arm] or stop_cpu[arm][-1] <= c),
            "Nonmonotone CPU at process stop",
        )
        stop_cpu[arm].append(c)
    require(
        min(used.values()) >= TARGET and finished["totals"] == list(used.values()),
        "Incorrect final times",
    )
    return dict(
        allocated_s={a: ns / NS for a, ns in used.items()},
        max_slot_overrun_s=overrun / NS,
        stopped_cpu_s={a: times[-1] for a, times in stop_cpu.items()},
        power_samples=dict(Counter(base.power(x) for x in [config, *slots])),
        power_by_arm={
            a: dict(Counter(base.power(s) for s in slots if s["arm"] == a)) for a in ARMS
        },
    )


def checked_records(path, arm, workers, slots, exclusions):
    """Remove periods of suspension from wall time using external windows."""
    windows = [s for s in slots if s["arm"] == arm]
    ends = [s["stop"] for s in windows]
    with path.open("rb") as f:
        ready = base.parse(next(f, b""))
        require(
            ready["kind"] == "ready"
            and ready["data"]["method"] == arm
            and ready["data"]["workers"] == workers
            and base.integer(ready["wall_ns"])
            and ready["wall_ns"] <= windows[0]["start"]
            and base.integer(ready["cpu_ns"]),
            "Invalid worker identity, workers or readiness",
        )
        prev_wall = prev_cpu = 0
        for line in f:
            if not line.endswith(b"\n"):
                exclusions["unterminated_bytes"] = len(line)
                break
            row = base.parse(line)
            wall, cpu = row["wall_ns"], row["cpu_ns"] - ready["cpu_ns"]
            require(
                base.integer(wall)
                and base.integer(cpu)
                and prev_cpu <= cpu
                and prev_wall <= wall,
                "Nonmonotone worker record",
            )
            prev_wall, prev_cpu = wall, cpu
            i = bisect_left(ends, wall)
            require(
                i < len(ends) and windows[i]["start"] <= wall,
                "Worker record outside active slot",
            )
            # Both the startup baseline and each ps sample are rounded to 0.01 s.
            lo = windows[i - 1]["cpu_s"] if i else 0
            require(
                lo - 0.02 <= cpu / NS <= windows[i]["cpu_s"] + 0.02, "Inconsistent CPU clocks"
            )
            elapsed = windows[i]["elapsed_ns"] - (ends[i] - wall)
            if elapsed > TARGET:
                exclusions["after_budget"] += 1
            else:
                yield elapsed, cpu, row["kind"], row["data"]


def accepted(data):
    root = data["root"]
    x, y = D(root["vx"]), D(root["vy"])
    require(XMIN < x < XMAX and YMIN < y < YMAX, "Accepted root outside open rectangle")
    with localcontext() as ctx:
        ctx.prec = 110
        return base.root_fields(root, data["proposal"])


def grouping(traces, eps):
    """Rebuild first-match groups at each tolerance in a fixed order."""
    groups = []
    sets = {arm: set() for arm in ARMS}
    for arm, trace in traces.items():
        distinct = []
        for x in trace["passes"]:
            if any(base.match(x, y, eps) for y in distinct):
                continue
            distinct.append(x)
            hits = [i for i, y in enumerate(groups) if base.match(x, y, eps)]
            require(len(hits) <= 1, "Ambiguous cross-method grouping")
            if not hits:
                hits = [len(groups)]
                groups.append(x)
            require(hits[0] not in sets[arm], "Nontransitive cross-method grouping")
            sets[arm].add(hits[0])
    return dict(
        **{a: len(s) for a, s in sets.items()},
        union=len(groups),
        shared_by_all=len(set.intersection(*sets.values())),
        pairwise={f"{a}+{b}": len(sets[a] & sets[b]) for a, b in combinations(ARMS, 2)},
        exclusive={
            a: len(sets[a].difference(*(sets[b] for b in ARMS if b != a))) for a in ARMS
        },
    )


def tiles(level):
    """Derive each tile and its clipped one-cell context directly from bounds."""
    scale = 2 ** (level - 8)
    xs = range(50 * scale + 1, 52 * scale)
    ys = range(18 * scale + 1, 57 * scale)

    def axis(points):
        return range((points.start - 1) // 8, (points.stop - 2) // 8 + 1)

    def rank(key):
        i, j = key
        return hashlib.sha256(f"Euler120-v1/{level}/{i}/{j}".encode()).digest()

    def clipped(k, bounds, margin):
        return range(
            max(bounds.start, 8 * k + 1 - margin), min(bounds.stop, 8 * k + 9 + margin)
        )

    for i, j in sorted(product(axis(xs), axis(ys)), key=rank):
        points = list(product(clipped(i, xs, 0), clipped(j, ys, 0)))
        context = set(product(clipped(i, xs, 1), clipped(j, ys, 1)))
        yield points, context


def validate_cell(d, arm):
    failed = "error" in d
    if failed:
        require(
            isinstance(d["error"], str)
            and d["error"]
            and "steps" not in d
            and "clearance" not in d,
            "Invalid grid rejection",
        )
    else:
        require(base.integer(d["steps"]) and d["steps"] > 0, "Invalid scan steps")
        require(base.number(d["clearance"]) and d["clearance"] > 1e-9, "Invalid scan distance")
    for name in ("events", "valley") if arm == "hybrid" else ("events",):
        events = d[name]
        require(
            isinstance(events, list)
            and all(base.number(t) and base.number(v) and t > 0 and v >= 0 for t, v in events),
            "Invalid sampled event",
        )
        if failed:
            require(not events, "Event on a failed grid site")
        elif name == "valley" or arm == "sofia":
            require(len(events) == 1, "Expected one speed minimum")


def candidates(arm, level, points, grid, tried):
    """Reconstruct local minima, previous attempts and paired fallbacks."""
    fields = (("events", arm != "sofia"),)
    if arm == "hybrid":
        fields += (("valley", False),)
    queue = []
    h = 3 / 2**level
    for i, j in points:
        neighbours = [
            grid[key]
            for key in product(range(i - 1, i + 2), range(j - 1, j + 2))
            if key in grid
        ]
        peaks = []
        valley = None
        for name, indexed in fields:
            for k, (time, speed) in enumerate(grid[i, j][name]):
                if speed > 0.35 or time <= 1:
                    continue
                lowest = min(
                    (d[name][k][1], d["i"], d["j"]) for d in neighbours if k < len(d[name])
                )
                if lowest != (speed, i, j):
                    continue
                peak = k + 1 if indexed else 0
                key = i * h, j * h, peak
                if key in tried:
                    continue
                tried.add(key)
                r = dict(
                    i=i, j=j, level=level, x=i * h, y=j * h, peak=peak, time=time, speed=speed
                )
                if indexed:
                    peaks.append(r)
                else:
                    valley = r
        if valley:
            nearby = sorted((abs(p["time"] - valley["time"]), p["peak"], p) for p in peaks)
            if nearby and nearby[0][0] <= 0.02 * valley["time"]:
                nearby[0][2]["fallback"] = valley
            else:
                queue.append(valley)
        queue.extend(peaks)
    return sorted(queue, key=lambda r: (r["speed"], r["i"], r["j"], r["peak"]))


def stream(arm):
    """Check every complete event against the next eligible operation."""
    grid, tried = {}, set()
    for level in range(9, 15):
        grid = {(2 * i, 2 * j): dict(d, i=2 * i, j=2 * j) for (i, j), d in grid.items()}
        for index, (points, context) in enumerate(tiles(level)):
            for point in sorted(context - grid.keys()):
                d = yield "cell"
                require(
                    (d["i"], d["j"]) == point and d["level"] == level,
                    "Unexpected grid location",
                )
                validate_cell(d, arm)
                grid[point] = d
            queue = candidates(arm, level, points, grid, tried)
            d = yield "tile"
            require(
                (d["level"], d["tile"], d["points"]) == (level, index, len(points)),
                "Unexpected tile",
            )
            require(d["selected"] == queue, "Wrong proposals, pairing or order")
            for item in queue:
                d = yield "result"
                require(d["proposal"] == item, "Result attached to wrong proposal")
                route = item["peak"]
                if "fallback" in item and d["status"] == "reject":
                    require("first_rejection" in d, "Paired rejection omitted its fallback")
                if "first_rejection" in d:
                    require(
                        "fallback" in item
                        and type(d["first_rejection"]) is str
                        and d["first_rejection"],
                        "Invalid fallback",
                    )
                    route = 0
                require(
                    base.integer(d["route"]) and d["route"] == route, "Wrong correction route"
                )
        d = yield "complete_level"
        require(d["level"] == level and d["size"] == len(grid), "Incorrect completed level")
    yield "exhausted"
    yield None


def trace(path, arm, workers, slots):
    exclusions = dict(unterminated_bytes=0, after_budget=0)
    rows, cells, closed, passes, roots, discoveries = [], [], [], [], [], []
    counts, rejects = Counter(), Counter()
    expected = stream(arm)
    wanted = next(expected)
    source = checked_records(path, arm, workers, slots, exclusions)
    for wall, cpu, kind, d in source:
        require(kind == wanted, f"Expected {wanted}, got {kind}")
        wanted = expected.send(d)
        if kind == "cell":
            cells.append(d)
            counts["sites"] += 1
            counts["grid_failures"] += int("error" in d)
            counts["recorded_steps"] += d.get("steps", 0)
        elif kind == "tile":
            counts["centres"] += d["points"]
            counts["pending"] = len(d["selected"])
            counts["paired"] += sum("fallback" in p for p in d["selected"])
        elif kind == "result":
            counts["attempts"] += 1
            counts["pending"] -= 1
            fallback = "first_rejection" in d
            counts["fallbacks"] += int(fallback)
            if fallback:
                rejects[d["first_rejection"]] += 1
            if d["status"] == "reject":
                require(
                    type(d["reason"]) is str
                    and d["reason"]
                    and "root" not in d
                    and "duplicate_of" not in d,
                    "Invalid rejection",
                )
                rejects[d["reason"]] += 1
            else:
                require(d["status"] == "pass" and "reason" not in d, "Unknown outcome")
                value = accepted(d)
                passes.append(value)
                counts["passes"] += 1
                dup = next(
                    (i for i, z in enumerate(roots) if base.match(value, z, D("1e-10"))), None
                )
                require(
                    (
                        "duplicate_of" not in d
                        if dup is None
                        else base.integer(d.get("duplicate_of")) and d["duplicate_of"] == dup
                    ),
                    "Inconsistent root grouping",
                )
                if dup is None:
                    roots.append(value)
                    discoveries.append(
                        dict(
                            elapsed_s=wall / NS,
                            cpu_s=cpu / NS,
                            route=d["route"],
                            fallback=fallback,
                        )
                    )
            counts["distinct"] = len(roots)
        elif kind == "complete_level":
            require(d["distinct"] == len(roots), "Wrong completed-level score")
        if kind in ("tile", "result") and not counts["pending"]:
            closed.append(len(rows) + 1)
            counts["tiles"] += 1
        rows.append((wall, cpu, dict(counts)))
    corrections = dict(
        paired=counts["paired"],
        triggered_fallbacks=counts["fallbacks"],
        logged_solver_outcomes=counts["attempts"] + counts["fallbacks"],
        logged_rejections=dict(rejects),
    )
    return dict(
        rows=rows,
        cells=cells,
        tiles=closed,
        passes=passes,
        discoveries=discoveries,
        exclusions=exclusions,
        corrections=corrections,
    )


def check_scans(traces):
    """The hybrid scan must reproduce each single-method event stream where comparable."""
    stats = {}
    for a, b in combinations(ARMS, 2):
        one, two = traces[a]["cells"], traces[b]["cells"]
        for p, q in zip(one, two):
            for k in ("i", "j", "level", "steps", "error", "clearance"):
                require(p.get(k) == q.get(k), f"Grid mismatch for {a} and {b} ({k})")
            if b == "hybrid":
                field = "valley" if a == "sofia" else "events"
                require(p["events"] == q[field], f"Hybrid {field} disagree with {a}")
        stats[f"{a}+{b}"] = min(len(one), len(two))
    return stats


def evaluate(folder, seconds=(), cpu=()):
    folder = Path(folder)
    require((folder / "finished.json").is_file(), "Incomplete or excluded run")
    config = base.parse((folder / "config.json").read_bytes())
    slots = [base.parse(s) for s in (folder / "slots.jsonl").read_bytes().splitlines()]
    timing = schedule(config, slots, base.parse((folder / "finished.json").read_bytes()))
    arms = {a: trace(folder / f"{a}.jsonl", a, config["workers"], slots) for a in ARMS}
    scans = check_scans(arms)
    m = min(len(t["tiles"]) for t in arms.values())
    prefix = {a: base.summarize(t, t["tiles"][m - 1] if m else 0) for a, t in arms.items()}
    goals = {0, 855 * NS, 890 * NS, 891 * NS, TARGET}
    goals.update(range(60 * NS, TARGET, 60 * NS))
    for sec in seconds:
        require(0 <= sec <= TARGET / NS, "Elapsed cut outside the experiment")
        goals.add(round(sec * NS))
    last = min(t["rows"][-1][1] if t["rows"] else 0 for t in arms.values())
    stopped = round(min(timing["stopped_cpu_s"].values()) * NS)
    budgets = {last, stopped}
    for sec in cpu:
        require(0 <= sec <= stopped / NS, "CPU cut outside the common budget")
        budgets.add(round(sec * NS))
    return dict(
        scope="logged numerical outcomes only",
        target_s=TARGET / NS,
        clock=timing,
        shared_scan_prefix=min(scans.values()),
        pairwise_scan_prefix=scans,
        common_completed_tiles=m,
        matched_tiles=prefix,
        exclusions={a: t["exclusions"] for a, t in arms.items()},
        corrections={a: t["corrections"] for a, t in arms.items()},
        matches_by_tolerance={
            tol: grouping(arms, D(tol)) for tol in ("1e-12", "1e-10", "1e-8")
        },
        cpu_through_common_last_event_s=last / NS,
        cpu_through_common_stop_s=stopped / NS,
        discoveries={a: t["discoveries"] for a, t in arms.items()},
        by_elapsed_s=[dict(cut_s=g / NS, **base.cut(arms, 0, g)) for g in sorted(goals)],
        by_cpu_s=[dict(cut_s=g / NS, **base.cut(arms, 1, g)) for g in sorted(budgets)],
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
        raise SystemExit(f"Three-way timing audit failed: {exc}") from exc
