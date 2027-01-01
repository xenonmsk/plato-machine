"""Score three searches from the external clock before any catalogue matching."""

from decimal import Decimal as D
from itertools import combinations

from score import NANO, check, completed_tiles, extract, load, records, same, summarize

ARMS = ("sofia", "trisolaris", "hybrid")
SCHEDULE = (0, 1, 2, 1, 2, 0, 2, 0, 1, 2, 1, 0, 1, 0, 2, 0, 2, 1)


def rollup(log):
    stats, roots, tiles = summarize(log)
    for root in roots:
        check(
            150 < 256 * D(root["vx"]) < 156 and 54 < 256 * D(root["vy"]) < 171,
            "Root outside the velocity strip",
        )
    stats["fallbacks"] = sum(
        r["kind"] == "result" and "first_rejection" in r["data"] for r in log
    )
    stats["solver_outcomes"] = stats["completed"] + stats["fallbacks"]
    return stats, roots, tiles


def score(folder, seconds=None, provisional=False):
    config = load(folder / "config.json")
    check(tuple(config["arms"]) == ARMS, "Wrong three-way design")
    slots = list(records(folder / "slots.jsonl"))
    done = (folder / "finished.json").is_file()
    check(provisional or done, "Incomplete trial")
    full = 6 * config["rounds"] * config["seconds"] * NANO
    elapsed = {a: 0 for a in ARMS}
    last = 0
    for j, s in enumerate(slots):
        name = ARMS[SCHEDULE[j % len(SCHEDULE)]]
        check(
            s["slot"] == j and s["arm"] == name and last <= s["start"] < s["stop"],
            "Overlapping or reordered slots",
        )
        dt = s["stop"] - s["start"]
        check(0 < min(config["seconds"] * NANO, full - elapsed[name]) <= dt, "Early stop")
        elapsed[name] += dt
        check(elapsed[name] == s["elapsed_ns"], "Inconsistent external clock")
        last = s["stop"]
    if done:
        end = load(folder / "finished.json")
        check(
            len(slots) == len(SCHEDULE) * config["rounds"]
            and end["target"] == full
            and end["totals"] == list(elapsed.values())
            and min(elapsed.values()) >= full,
            "Incomplete allocation",
        )
    budget = min(full, min(elapsed.values()))
    if seconds is not None:
        check(0 < seconds * NANO <= budget, "Time cut outside trial")
        budget = int(seconds * NANO)
    logs = {a: extract(folder, a, slots, budget) for a in ARMS}
    sizes = {a: completed_tiles(logs[a]) for a in ARMS}
    n = min(map(len, sizes.values()))
    scores, roots, shared = {}, {}, {}
    indices = None
    for a in ARMS:
        scores[a], roots[a], tiles = rollup(logs[a])
        if indices is None:
            indices = tiles[:n]
        check(indices == tiles[:n], "Inconsistent common tile order")
        shared[a] = rollup(logs[a][: sizes[a][n - 1]] if n else [])[0]
    union = []
    for group in roots.values():
        for r in group:
            if not any(same(old, r) for old in union):
                union.append(r)
    overlap = {
        a + "+" + b: sum(any(same(r, s) for s in roots[b]) for r in roots[a])
        for a, b in combinations(ARMS, 2)
    }
    summary = dict(
        status="complete" if done else "partial",
        matched_seconds=budget / NANO,
        workers=config["workers"],
        allocated_seconds={k: v / NANO for k, v in elapsed.items()},
        common_complete_tiles=n,
        by_time=scores,
        common_prefix=shared,
        pairwise=overlap,
        union=len(union),
    )
    return summary, roots
