"""Check the saved records and aggregate costs. Timings are empirical inputs."""

import argparse
import json
from fractions import Fraction as Q

from run import ARMS, HERE, PROTOCOL, S, check_sources, need, schedule, seed, sources

# isort: split
from solve import SAMPLE_PROFILES, reproduce


def budget(sample):
    for name in ("seed_time", "correction", "certification", "total"):
        t = sample[name]
        need(
            t["cpu_us"] == t["self_cpu_us"] + t["children_cpu_us"]
            and all(type(x) is int and x >= 0 for x in t.values()),
            "time fields",
        )
    for name in ("cpu_us", "wall_ns"):
        need(
            sum(sample[k][name] for k in ("seed_time", "correction", "certification"))
            <= sample["total"][name] + 2,
            "time ordering",
        )
    need(sample["total"]["cpu_us"] > 0, "zero time")


def inspect(src, t):
    key = t["inputs"]
    c = seed(key, t["arm"])
    need(Q(t["seed"]) == c, "different seed")
    ds = t["changes"]
    n = len(ds)
    need(
        0 < n <= 7
        and all(type(x) is int for x in ds)
        and abs(ds[-1]) * 10**31 < S
        and all(abs(x) * 10**31 >= S for x in ds[:-1]),
        "step rule",
    )
    need(
        t["calls"] == dict(rough=10 * n, slope=2 * n, refine=4 * n, point=2, box=2),
        "native work",
    )
    budget(t)
    result = t["result"]
    r = result["receipt"]
    need(r["inputs"] == key and r["center"][0] == int(c * S) - sum(ds[:-1]), "Newton handoff")
    reproduce(src, result)
    lo, hi = map(Q, result["mass"])
    need(0 <= hi - lo < Q(1, 10**30), "resolution")
    return min(abs(c - lo), abs(c - hi)) if not lo <= c <= hi else Q(0), max(
        abs(c - lo), abs(c - hi)
    )


def pair(a, b):
    for x, y in ((a, b), (b, a)):
        key = x["receipt"]["inputs"]
        center = Q(x["receipt"]["center"][0], S)
        w = Q(1, 2 ** SAMPLE_PROFILES[tuple(key[:2])][1])
        lo, hi = map(Q, y["mass"])
        need(center - w < lo <= hi < center + w, "different local crossing")
    for field in ("mass", "period"):
        L, U = map(Q, a[field])
        l2, u2 = map(Q, b[field])
        need(max(L, l2) <= min(U, u2), "disjoint " + field)


def review(data, src):
    need(data["protocol"] == PROTOCOL, "different study")
    rows = data["samples"]
    for (args, arm), t in zip(schedule(), rows, strict=True):
        need(t["inputs"] == list(args) and t["arm"] == arm, "test order")
        if t["status"] != "confirmed":
            print("UNRESOLVED", args, arm, t.get("reason"))
            continue
        lo, hi = inspect(src, t)
        print(
            *args,
            arm,
            "steps",
            len(t["changes"]),
            "seed error [%.8g, %.8g]" % (float(lo), float(hi)),
            "calls",
            sum(t["calls"].values()),
            "CPU",
            t["total"]["cpu_us"] / 1e6,
            "wall",
            t["total"]["wall_ns"] / 1e9,
        )
    need(all(t["status"] == "confirmed" for t in rows), "incomplete comparisons")
    for a, b in zip(rows[::2], rows[1::2], strict=True):
        pair(a["result"], b["result"])
    print("Common setup", data["setup"])
    totals = {}
    for arm in ARMS:
        g = [t for t in rows if t["arm"] == arm]
        totals[arm] = sum(t["total"]["cpu_us"] for t in g)
        print(
            arm,
            "steps",
            sum(len(t["changes"]) for t in g),
            "calls",
            sum(sum(t["calls"].values()) for t in g),
            "CPU",
            totals[arm] / 1e6,
            "wall",
            sum(t["total"]["wall_ns"] for t in g) / 1e9,
            "CPU by stage",
            [
                sum(t[k]["cpu_us"] for t in g) / 1e6
                for k in ("seed_time", "correction", "certification")
            ],
        )
    print("midpoint/theory CPU ratio", totals["midpoint"] / totals["theory"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=str, nargs="?", default=HERE / "results.json")
    args = p.parse_args()
    check_sources()
    with open(args.input) as f:
        review(json.load(f), sources())
