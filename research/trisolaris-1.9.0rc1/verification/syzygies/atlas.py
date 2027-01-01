"""Prove finite prefix and shape-map bounds for the reference cells."""

from __future__ import annotations

import argparse
import csv
import json
from concurrent.futures import ThreadPoolExecutor
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction as Q
from itertools import permutations, product
from math import isqrt
from pathlib import Path

from cells import CREDIT, HERE, arguments, compute, inspect, interval, require, square, unique
from flint import arb, ctx

N = range(4, 41, 4)
NAMES = {
    "G2": ("G", None),
    "G3": ("G", None),
    **{"A" + str(k): ("A", None) for k in range(1, 9)},
    **{
        "B" + s: ("B", None)
        for s in (
            "111 112 113 121 122 123 131 132 133 212 213 221 222 223 231 232 312 313 321 323 331 332 333"
        ).split()
    },
    **{f"{g}{n:02}": (g, n) for g in "CDEF" for n in N},
}
H = 1 << 256
LO = Q(isqrt(3 * H * H), H)
HI = LO + Q(1, H)


def read(path):
    return json.loads(path.read_text(), object_pairs_hook=unique)


def cases():
    rows = read(HERE / "cases.json")
    require(
        len(rows) == len(NAMES) and set(NAMES) == {p["id"] for p in rows},
        "Incomplete input list",
    )
    for p in rows:
        g, n = NAMES[p["id"]]
        require((g, n) == (p["family"], p["n"]), "Case ID mismatch")
        args = p["input"]
        arguments(args)
        require(args["length"] == {"A": 4, "G": 1}.get(g, 3), "Wrong prefix length")
        require(
            args["masses"] == (["1"] * 3 if g in "AC" else ["2", "3", "4"]), "Wrong mass centre"
        )
        mb = args["mass_bits"]
        x, y = map(Q, (args["x"], args["y"]))
        h = Q(1, 1 << args["bits"])
        if g == "A":
            require(
                0 < mb <= 67 and x > h and (x + h + Q(1, 2)) ** 2 + (y + h) ** 2 < 1,
                "Outside the common mass cube or fundamental domain",
            )
        elif g == "G":
            require(
                0 < mb <= 152 and 0 < x < Q(1, 100) and y - h < LO / 2 - x < HI / 2 - x < y + h,
                "Endpoint box misses the ray or mass cube",
            )
        elif g == "B":
            require(0 < mb <= 75, "Outside the common mass cube")
        else:
            r = Q(1, 1 << n)

            def target(s):
                k = {"C": -1, "D": -1, "E": s + 2, "F": s - 2}[g]
                return s / 2 + k * r

            require(
                mb == 0 and abs(x - r) < h and y - h < target(LO) < target(HI) < y + h,
                "Cell misses exact ray",
            )
    return rows


def branches(named):
    """Each record is one actual release region and a label map old -> new."""
    children = {}
    for name, word in named.items():
        perms = permutations("123") if name.startswith("A") else ["123"]
        if name.startswith("B"):
            require(name == "B" + word, "Mismatch in direct labelled witness")
        for p in perms:
            w = "".join(p[int(label) - 1] for label in word)
            for k in range(1, len(w)):
                children.setdefault(w[:k], {}).setdefault(w[k], (name, "".join(p)))
    for k in [1, 2]:
        require(
            all("".join(letters) in children for letters in product("123", repeat=k)),
            "Missing parent",
        )
    require(all(len(v) >= 2 for v in children.values()), "Branch not witnessed")
    return children


def ball(q):
    return arb(q.numerator) / q.denominator


def exact(endpoint):
    m, e = endpoint.man_exp()
    return int(m) * Q(2) ** int(e)


def exponent(previous, current):
    """Outward bounds for log2(size(previous)/size(current))/4."""
    a, b = previous
    c, d = current
    with ctx.workprec(192):
        den = 8 * arb(2).log()
        left = exact((ball(a / d).log() / den).lower())
        right = exact((ball(b / c).log() / den).upper())
    scale = 10**7
    return (int((left * scale) // 1), int(-((-right * scale) // 1)))


def ratio(numerator, denominator):
    return numerator[0] / denominator[1], numerator[1] / denominator[0]


def metrics(row):
    spec = row["input"]
    x, y = map(Q, (spec["x"], spec["y"]))
    h = Q(1, 1 << spec["bits"])
    a = square((x - h, x + h))
    b = square((y - h - HI / 2, y + h - LO / 2))
    r2 = a[0] + b[0], a[1] + b[1]
    require(r2[0] > 0, "Distance from the equilateral point unresolved")
    for event in row["events"]:
        inertia = interval(event["I"])
        yield inertia, ratio(square(inertia), r2), ratio(inertia, r2)


def rays(rows):
    for g in "CDEF":
        old = None
        for n in N:
            key = f"{g}{n:02}"
            row = rows[key]
            items = list(metrics(row))
            if old is not None:
                for j, ((inertia, q2, r2), (ip, qp, rp)) in enumerate(zip(items, old), 1):
                    require(inertia[1] < ip[0], "Squared size does not decrease")
                    lo, hi = exponent(ip, inertia)
                    yield [
                        key,
                        row["word"],
                        j,
                        f"{lo // 10**7}.{lo % 10**7:07d}",
                        f"{hi // 10**7}.{hi % 10**7:07d}",
                        int(q2[1] < qp[0]),
                        int(r2[0] > rp[1]),
                    ]
            old = items


def write(path, header, values):
    with path.open("x", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(values)


def decimal_bound(q, upper=False):
    with localcontext() as context:
        context.prec = 25
        context.rounding = ROUND_CEILING if upper else ROUND_FLOOR
        return str(Decimal(q.numerator) / Decimal(q.denominator))


def events(rows):
    for name, row in sorted(rows.items()):
        last = Q(0)
        for index, event in enumerate(row["events"], 1):
            fields = []
            for column in ("time", "x", "y", "I"):
                a, b = interval(event[column])
                fields.extend((decimal_bound(a), decimal_bound(b, True)))
            require(Q(fields[0]) > last, "Rounded time brackets overlap")
            last = Q(fields[1])
            for bound in (event["slope"], event["margin"], row["clearance"]):
                fields.append(decimal_bound(interval(bound)[0]))
            yield [name, index, event["middle"], *fields]


EVENT_COLUMNS = "witness event middle t_low t_high X_low X_high Y_low Y_high I_low I_high slope_min margin_min clearance_min"


def check_reference(out):
    require(
        (HERE / "branches.csv").read_text() == (out / "branches.csv").read_text(),
        "Witness paths changed",
    )

    def table(path):
        with path.open(newline="") as f:
            return list(csv.reader(f))

    old, new = table(HERE / "events.csv"), table(out / "events.csv")
    require(len(old) == len(new) == 224 and old[0] == new[0], "Event table changed")
    for x, y in zip(old[1:], new[1:]):
        require(x[:3] == y[:3], "Event identity changed")
        for i in (3, 5, 7, 9):
            require(
                max(Q(x[i]), Q(y[i])) <= min(Q(x[i + 1]), Q(y[i + 1])),
                "Disjoint event intervals",
            )
        require(all(Q(v) > 0 for v in x[11:] + y[11:]), "Invalid lower bound")
    old, new = table(HERE / "rays.csv"), table(out / "rays.csv")
    require(len(old) == len(new) == 109 and old[0] == new[0], "Ray table changed")
    for x, y in zip(old[1:], new[1:]):
        require(x[:3] + x[5:] == y[:3] + y[5:], "Ray word or bound changed")
        require(max(Q(x[3]), Q(y[3])) <= min(Q(x[4]), Q(y[4])), "Disjoint exponent intervals")


def report(rows, out):
    words = {k: inspect(v) for k, v in rows.items()}
    total = sum(map(len, words.values()))
    left, right = [Q(rows[k]["input"]["x"]) for k in ("G2", "G3")]
    require(
        words["G2"] == "2"
        and words["G3"] == "3"
        and (left, right) == (Q(1476846, 2**31), Q(1476847, 2**31)),
        "Missing opposite sectors",
    )
    require(
        all(
            words[f"{g}{n:02}"]
            == {"C": "321", "D": "321" if n <= 8 else "231", "E": "213", "F": "231"}[g]
            for g in "CDEF"
            for n in N
        ),
        "Unexpected ray word",
    )
    require(
        [words[f"A{j}"] for j in range(1, 9)]
        == "3333 3332 3323 3321 3232 3231 3213 3212".split(),
        "Reference word changed",
    )
    counts = {}
    lines = []
    for group in "AB":
        tree = branches({k: w for k, w in words.items() if k.startswith(group)})
        counts[group] = [sum(len(t) == 1 for t in tree)]
        for i in range(1, max(map(len, tree)) + 1):
            counts[group].append(sum(len(v) for t, v in tree.items() if len(t) == i))
        for p in sorted(tree, key=lambda w: (len(w), w)):
            for child in sorted(tree[p]):
                lines.append([group, p, child, *tree[p][child]])
    require(counts == {"A": [3, 9, 21, 45], "B": [3, 9, 23]}, "Branch counts changed")
    stats = list(rays(rows))
    write(out / "events.csv", EVENT_COLUMNS, events(rows))
    write(out / "branches.csv", "family parent extension witness label_map", lines)
    write(
        out / "rays.csv",
        "witness word event exponent_low exponent_high quadratic_ratio_decreases size_ratio_increases",
        stats,
    )
    summary = {
        "first_binary_bracket": [str(left), str(right)],
        "cases": len(rows),
        "crossings": total,
        "prefix_counts": counts,
        "successive_pairs": len(stats),
        "quadratic_ratio_decreases": sum(s[-2] for s in stats),
        "size_ratio_increases": sum(s[-1] for s in stats),
    }
    require(
        summary["quadratic_ratio_decreases"] == summary["size_ratio_increases"] == 108,
        "Finite inequality no longer resolved",
    )
    check_reference(out)
    print(json.dumps(summary, indent=2))


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    p.add_argument(
        "output", type=Path, help="New directory for exact enclosures and derived tables"
    )
    p.add_argument("--jobs", type=int, default=1, choices=range(1, 33))
    p.add_argument(
        "--read",
        type=Path,
        help="Only check stored enclosures and recompute tables. Skip integration.",
    )
    a = p.parse_args()
    todo = cases()
    a.output.mkdir(parents=True, exist_ok=False)

    saved = None
    if a.read and a.read.is_file():
        items = [
            json.loads(line, object_pairs_hook=unique)
            for line in a.read.read_text().splitlines()
        ]
        require(len(items) == len(todo), "Wrong number of stored cells")
        saved = {item["id"]: item["cell"] for item in items}
        require(set(saved) == set(NAMES), "Missing or duplicate cells")

    def run(record):
        name = record["id"]
        spec = record["input"]
        file = name + ".json"
        if a.read:
            r = read(a.read / file) if saved is None else saved[name]
            require(r["input"] == spec, "Input mismatch")
            inspect(r)
        else:
            r = compute(spec)
            with (a.output / file).open("x") as f:
                json.dump(r, f, allow_nan=False)
                f.write("\n")
        return name, r

    if a.read:
        print("Stored data only. No integration performed.")
    with ThreadPoolExecutor(a.jobs) as pool:
        rows = dict(pool.map(run, todo))
    report(rows, a.output)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, TypeError, ArithmeticError, KeyError, OSError) as exc:
        raise SystemExit("No atlas result: " + str(exc))
