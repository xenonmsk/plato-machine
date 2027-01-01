"""Verify the released atlas, or replay a single interval proof from its centre."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import re
import sys
from collections import Counter
from decimal import Decimal
from fractions import Fraction
from itertools import combinations
from pathlib import Path

# The source checkout contains the verifier and generator as separate modules.
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "verification" / "arb_chain"))
sys.path.insert(0, str(ROOT.parent / "src"))
from chain import enclose, ensure, read  # noqa: E402
from evidence import exact, inspect, rounding, separate  # noqa: E402
from flint import ctx  # noqa: E402
from prove import parse  # noqa: E402

from trisolaris.discovery import symbolic_block  # noqa: E402

LABEL = re.compile(r"S(\d{4})_(\d+)_(\d+)_(-?1)\Z")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def check_numerical(item):
    ensure(item["numerical_pass"] is True and not item["reasons"], "Unresolved control")
    ensure(0 <= item["endpoint_discrepancy"] <= 1e-8, "Different sampled endpoints")
    for (factor, tol), record in zip(
        ((0.21, 2e-21), (0.13, 2e-23)), item["checks"], strict=True
    ):
        ensure(
            record["factor"] == factor and record["tolerance"] == tol,
            "Incorrect numerical control",
        )
        ensure(
            record["word_equal"] is True
            and record["steps"] > 0
            and record["evaluations"] > record["steps"],
            "Unresolved sampled word",
        )
        ensure(record["clearance_sample"] >= 1.0e-7, "Low sampled separation")
        for k, limit in [
            ("position_gap", 3.0e-7),
            ("velocity_gap", 3.0e-7),
            ("dilation", 2.0e-6),
            ("energy_drift", 1.0e-10),
            ("angular_momentum_drift", 1.0e-10),
            ("centroid_balance", 1.0e-10),
        ]:
            ensure(0 <= record[k] <= limit, "Unresolved numerical " + k)


def read_records(fresh=None):
    with (ROOT / "inputs.csv").open() as f:
        names = list(csv.DictReader(f))
    checks = fresh if fresh else ROOT / "numerical-checks.jsonl"
    candidates = (ROOT / "candidates.jsonl").read_bytes().splitlines()
    seen = set()
    for meta, raw, line in zip(
        names, candidates, checks.read_bytes().splitlines(), strict=True
    ):
        r = parse(raw)
        c = parse(line)
        key = r["id"]
        match = LABEL.fullmatch(key)
        ensure(match and key == c["id"] == meta["id"] and key not in seen, "Unexpected ID")
        seen.add(key)
        parent, m, ell, sign = map(int, match.groups())
        ensure(parent > 1 and 0 < ell < m and math.gcd(m, ell) == 1, "Invalid phase")
        ensure(
            (parent, m, ell, sign)
            == tuple(int(meta[k]) for k in ("parent_row", "m", "ell", "sign")),
            "Metadata mismatch",
        )
        ensure(
            (m, ell, sign) == (r["m"], r["ell"], r["sign"])
            and all(type(r[k]) is int for k in ("m", "ell", "sign")),
            "Invalid branch",
        )
        ensure(sha(raw) == meta["sha256"] == c["sha256"], "Changed shooting input")
        check_numerical(c)
        yield meta, r, raw


def intervals():
    """Existing releases, with exact rational endpoints."""
    table = parse((ROOT.parent / "data/intervals.json").read_bytes())
    denom = int(table["denominator"])
    out = []
    for r in table["orbits"]:
        t = r["phases"][0]["T_star"]
        out.append((Fraction(int(t["lo_num"]), denom), Fraction(int(t["hi_num"]), denom)))
    for key in (
        "validation/row-1.json",
        "validation/row-2.json",
        "encounters/grid.cert.json",
        "encounters/s60.cert.json",
        "narrow/local.cert.json",
    ):
        b = parse((ROOT.parent / "examples" / key).read_bytes())["bounds"]
        out.append(tuple(Fraction(k, b["denominator"]) for k in b["T_star"]))
    ensure(len(out) == 105, "Missing earlier intervals")
    return out


def get_proof(key, raw):
    ensure(LABEL.fullmatch(key), "Unsafe record name")
    path = ROOT / "proofs" / (key + ".json.gz")
    if not path.exists():
        return None
    evidence = parse(gzip.decompress(path.read_bytes()))
    ensure(evidence["id"] == key and evidence["input_sha256"] == sha(raw), "Witness not linked")
    proof = evidence["witness"]
    ensure(proof["precision"] == 352, "Wrong working precision")
    return proof


def replay(key, proof, workers):
    cfg = proof["profile"]
    ensure(
        len(cfg) == 4
        and all(type(i) is int for i in cfg[:3])
        and 96 <= cfg[0] <= 640
        and 16 <= cfg[1] <= 110
        and 8 <= cfg[2] <= cfg[1]
        and 0.005 <= cfg[3] <= 0.15,
        "Bad profile",
    )
    ensure(
        type(proof["radius_exponent"]) is int and 32 <= proof["radius_exponent"] <= 200,
        "Bad radius",
    )
    x = [[read(v) for v in row] for row in proof["center"]]
    ensure(len(x) <= 512 and all(len(row) == 6 for row in x), "Bad dimension")
    expected = proof["stability"]
    ensure(expected["order"] in ("balanced", "sequential"), "Bad multiplication order")
    fresh = enclose(
        x,
        read(proof["energy"]),
        tuple(cfg),
        proof["radius_exponent"],
        workers,
        balanced=expected["order"] == "balanced",
    )
    ensure(fresh == proof, "Replayed values differ for " + key)
    print("Fresh interval replay passed for", key, flush=True)


def provisional_triangle(q):
    points = [tuple(map(float, z)) for z in q]
    a, b, c = sorted(math.dist(i, j) for i, j in combinations(points, 2))
    x = (b * b - a * a) / (2 * c * c)
    return str(x), str(math.sqrt(max(0, b * b / (c * c) - (x + 0.5) ** 2)))


def table_string(rows):
    text = io.StringIO()
    writer = csv.DictWriter(text, fieldnames=rows[0].keys(), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return text.getvalue()


def derive(redo=None, workers=1, fresh=None):
    ctx.prec = 352
    table, starts, view, metrics = [], [], [], {}
    previous = intervals()
    neighbours = []
    count = Counter()
    parents = {}
    checked = 0
    for meta, r, raw in read_records(fresh):
        key = r["id"]
        parent = int(meta["parent_row"])
        ensure(parents.setdefault(parent, r["seed"]) == r["seed"], "Inconsistent parent data")
        p = get_proof(key, raw)
        block = symbolic_block(r["syzygy"])
        if p is None:
            ensure(redo not in (key, "all"), "No witness for " + key)
            period = r["Ts"]
            x, y = provisional_triangle(r["q0"])
            status = "numerical"
            stability = "not_evaluated"
            span_width = distance = ""
        else:
            q = inspect(p, r)
            if redo in (key, "all"):
                replay(key, p, workers)
                checked += 1
            metrics[key] = q
            stability = q["stability"]
            period = rounding(q["T_star"])
            x, y = (rounding(q["brakes"][0][k]) for k in ("x", "y"))
            status = "certified"
            lo, hi = map(exact, q["T_star"])
            span_width = str(hi - lo)
            distance = q["minimum_distance_lower"]
            for a, b in previous:
                ensure(b < lo or a > hi, "Unresolved overlap with previous collection")
                ensure(a <= b, "Invalid prior interval")
            for i, phase in enumerate(q["brakes"]):
                starts.append(
                    dict(
                        id=key,
                        brake=i,
                        x=rounding(phase["x"]),
                        y=rounding(phase["y"]),
                        T_free=rounding(phase["T_free"]),
                        T_star=period,
                    )
                )
        table.append(
            dict(
                id=key,
                parent_row=parent,
                m=r["m"],
                ell=r["ell"],
                sign=r["sign"],
                T_star=period,
                x=x,
                y=y,
                status=status,
                linear_stability=stability,
                sampled_block=block,
                sampled_word_length=len(r["syzygy"]),
                period_width_fraction=span_width,
                distance_lower_fraction=distance,
            )
        )
        view.append(
            dict(
                id=key,
                parent=parent,
                m=r["m"],
                ell=r["ell"],
                sign=r["sign"],
                period=period,
                x=x,
                y=y,
                status=status,
                block=block,
                stability=stability,
            )
        )
    ensure(table and (not redo or checked), "Empty collection or unknown record")
    for (i, a), (j, b) in combinations(metrics.items(), 2):
        method, gap = separate(a, b)
        count[method] += 1
        u, v = exact(a["T_star"][0]), exact(b["T_star"][0])
        if abs(u - v) * 10**7 < max(u, v):
            neighbours.append(
                dict(first=i, second=j, separated_by=method, lower_bound=str(gap))
            )
    ensure(
        {p.name for p in (ROOT / "proofs").glob("*.json.gz")}
        == {k + ".json.gz" for k in metrics},
        "Orphaned proofs",
    )
    summary = dict(
        records=len(table),
        parents=len(parents),
        included=len(metrics),
        certified_parents=len({a["parent_row"] for a in table if a["id"] in metrics}),
        pairs_by_invariant=dict(count),
        comparisons_with_previous=105 * len(metrics),
        sampled_blocks=len({a["sampled_block"] for a in table}),
        distinct_sampled_words=len({r["syzygy"] for _, r, _ in read_records()}),
        stability=dict(Counter(a["linear_stability"] for a in table)),
        min_period=min((r["T_star"] for r in table), key=Decimal),
        max_period=max((r["T_star"] for r in table), key=Decimal),
        near_periods=neighbours,
    )
    ensure(len(starts) > 0, "No included records")
    return {
        "orbits.csv": table_string(table),
        "phases.csv": table_string(starts),
        "summary.json": json.dumps(summary, indent=2, allow_nan=False) + "\n",
        "../site/atlas.js": "window.orbitAtlas = "
        + json.dumps(view, allow_nan=False, indent=2)
        + ";\n",
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--replay", metavar="ID_OR_ALL")
    p.add_argument("--workers", type=int, choices=range(1, 33), default=1)
    p.add_argument(
        "--fresh", type=Path, help="Fresh JSON Lines output of reproduction/cartesian.py"
    )
    args = p.parse_args()
    output = derive(args.replay, args.workers, args.fresh)
    for name, content in output.items():
        ensure((ROOT / name).read_text() == content, "Changed derived file " + name)
    summary = json.loads(output["summary.json"])
    print(
        "Stored data consistent.",
        summary["included"],
        "inclusions across",
        summary["certified_parents"],
        "parents.",
    )
    if not args.replay:
        print("No interval integration was performed.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, ArithmeticError, TypeError) as e:
        raise SystemExit("Inconclusive: " + str(e))
