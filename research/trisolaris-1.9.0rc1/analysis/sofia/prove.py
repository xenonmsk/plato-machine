"""Validate a numbered Euler half-twist or inspect six sample flight receipts."""

import argparse
import hashlib
import json
import subprocess
from fractions import Fraction as Q
from pathlib import Path

from catalogue import CREDIT, HERE, arb, ctx, require, sources, spectrum, tables
from validate import I, dyadic, inspect, matched

FORMAT = "trisolaris.half-twist.v1"
SAMPLE = (1, 2, 3, 6, 7, 9)
KERNELS = ("half", "primitive")


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def unique(items):
    result = dict(items)
    require(len(items) == len(result), "duplicate JSON key")
    return result


def profile(cfg):
    require(
        isinstance(cfg, list) and len(cfg) == 5 and all(type(v) is int for v in cfg[:4]),
        "invalid profile",
    )
    b, d, v, r, h = cfg
    require(isinstance(h, str) and len(h) <= 12 and 0.005 <= float(h) <= 0.15, "mesh factor")
    require(
        96 <= b <= 640 and 16 <= d <= 150 and 8 <= v <= d and 24 <= r < b - 16, "profile range"
    )


def native(row, cfg):
    profile(cfg)
    results = []
    hashes = {}
    for name in KERNELS:
        path = HERE / "build" / name
        hashes[name] = sha(path.read_bytes())
        out = subprocess.run([path, *row[:3], *map(str, cfg)], capture_output=True, text=True)
        require(
            out.returncode == 0 and not out.stderr, f"{name}: {out.stderr.strip() or 'failed'}"
        )
        results.append(out.stdout)
    return *results, hashes


def input_centres(row, bits):
    with ctx.workprec(bits):
        centres = []
        for i, token in enumerate(row[:3]):
            m, e = arb(token).mid().man_exp()
            centres.append(f"{int(m):x} {int(e) - (i == 2):x} 0 0")
    return centres


def record(j, row, cfg, half, primitive, hashes):
    lines = half.splitlines()
    require(lines[1:4] == input_centres(row, cfg[0]), "different native launch rounding")
    # The original decimal inputs are supplied separately by the reader.
    proof = dict(
        format=FORMAT,
        row=j,
        input_sha256=sha(" ".join(row).encode("ascii")),
        profile=cfg,
        flight=[lines[0], *lines[4:]],
        exclusion=primitive.splitlines(),
        native_sha256=hashes,
        credit=CREDIT,
    )
    proof["record_sha256"] = fingerprint(proof)
    return proof


def fingerprint(proof):
    fields = {k: v for k, v in proof.items() if k != "record_sha256"}
    return sha(
        json.dumps(fields, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()
    )


def check(record, rows, angles):
    require(record["record_sha256"] == fingerprint(record), "receipt digest mismatch")
    require(set(record["native_sha256"]) == set(KERNELS), "missing native digest")
    require(record["format"] == FORMAT and record["credit"] == CREDIT, "unknown receipt")
    j = record["row"]
    require(type(j) is int and 1 <= j <= len(rows), "invalid source row")
    row = rows[j - 1]
    require(
        record["input_sha256"] == sha(" ".join(row).encode("ascii")), "input digest mismatch"
    )
    cfg = record["profile"]
    profile(cfg)
    lines = record["flight"]
    raw = "\n".join([lines[0], *input_centres(row, cfg[0]), *lines[1:]])
    result = inspect(raw, row, cfg)
    steps, margin = record["exclusion"]
    require(0 < int(steps) <= 100000 and dyadic(margin).lo > 0, "primitive period unresolved")
    result.update(exclusion_steps=int(steps), exclusion_margin=str(dyadic(margin).lo), row=j)
    # Auxiliary comparisons with printed values only, never solver inputs.
    with ctx.workprec(360):
        modes = sorted(spectrum(angles[10 * (j - 1) : 10 * j], j))
    indices = [I(*z) for z in result["indices"]]
    result["printed_indices_compatible"] = len(indices) == 2 and all(
        z.overlaps(I(2 * x - Q(2, 10**40), 2 * x + Q(2, 10**40)))
        for z, (x, _, _) in zip(indices, modes, strict=True)
    )
    result["printed_period_inside"] = I(*result["T_star"]).contains(Q(row[3]))
    return result


def compare_replay(p, q):
    require(p["row"] == q["row"] and p["domain"] == q["domain"], "different root domain")
    require(
        p["classification"] == q["classification"]
        and p["nonresonant_through"] == q["nonresonant_through"],
        "spectral conclusion changed",
    )
    for a, b in zip(p["indices"], q["indices"], strict=True):
        require(I(*a).overlaps(I(*b)), "disjoint spectral bounds")


def check_sample(results):
    require(set(results) == set(SAMPLE), "missing sample")
    for p in results.values():
        require(
            p["classification"] == "simple_elliptic" and p["nonresonant_through"] == 24,
            "unresolved spectrum",
        )
        require(
            p["printed_indices_compatible"] and p["printed_period_inside"],
            "published controls disagree",
        )
    require(matched(results[6], results[7]), "half-period link not enclosed")
    seen = []
    for i in (1, 2, 3, 6, 9):
        p = I(*results[i]["T_star"])
        require(not any(p.overlaps(q) for q in seen), "period comparison inconclusive")
        seen.append(p)


def display(results):
    def bound(t, direction):
        scale = 10**8
        a = (Q(t) * scale * direction) // 1 * direction
        i, j = divmod(abs(a), scale)
        return ("-" if a < 0 else "") + f"{i}.{j:08d}"

    def enclosure(values):
        return "[" + bound(values[0], 1) + ", " + bound(values[1], -1) + "]"

    print("row | T* | distance >= | reduced spectrum | indices | nonresonance order")
    for j, p in results.items():
        print(
            j,
            enclosure(p["T_star"]),
            bound(p["clearance"], 1),
            p["classification"],
            " ".join(map(enclosure, p["indices"])),
            p["nonresonant_through"],
            sep=" | ",
        )


def main():
    cli = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    cli.add_argument("folder", type=Path)
    action = cli.add_mutually_exclusive_group()
    action.add_argument(
        "--integrate",
        action="store_true",
        help="Recompute both validated integrations for each stored case",
    )
    action.add_argument("--row", type=int, help="Validate a new numbered input")
    action.add_argument("--inspect", type=Path, help="Check a single stored receipt")
    cli.add_argument(
        "--profile",
        nargs=5,
        metavar=("BITS", "DEGREE", "VAR", "RADIUS_BITS", "STEP"),
        help="Use with --row",
    )
    cli.add_argument(
        "-o",
        "--output",
        type=Path,
        help="New directory for receipts and derived rational bounds",
    )
    args = cli.parse_args()
    require(not args.profile or args.row is not None, "profile requires --row")
    data = tables(args.folder)
    rows, _ = sources(data)
    angles = data["res_eig_angles.txt"]
    if args.output:
        args.output.mkdir()
    if args.row is not None:
        require(
            args.output is not None and 1 <= args.row <= len(rows),
            "supply a row in range and -o",
        )
        cfg = (
            [*map(int, args.profile[:4]), args.profile[4]]
            if args.profile
            else [240, 65, 42, 96, ".063"]
        )
        j = args.row
        row = rows[j - 1]
        receipts = [record(j, row, cfg, *native(row, cfg))]
    elif args.inspect:
        receipts = [json.loads(args.inspect.read_text(), object_pairs_hook=unique)]
    else:
        receipts = json.loads((HERE / "sample.json").read_text(), object_pairs_hook=unique)
    results = {}
    if not args.integrate and args.row is None:
        print("Stored enclosures assumed. No new integration.")
    for item in receipts:
        result = check(item, rows, angles)
        j = result["row"]
        require(j not in results, "duplicate start")
        if args.integrate:
            row, cfg = rows[j - 1], item["profile"]
            item = record(j, row, cfg, *native(row, cfg))
            fresh = check(item, rows, angles)
            compare_replay(result, fresh)
            result = fresh
        results[j] = result
        if args.output:
            with (args.output / f"row-{j}.json").open("x") as f:
                print(json.dumps(item, indent=2), file=f)
    if args.row is None and not args.inspect:
        check_sample(results)
        print(
            "Six starts. Five disjoint least periods. Row 6 normalizes into row 7 at half period."
        )
    if args.output:
        with (args.output / "bounds.json").open("x") as f:
            print(json.dumps(results, indent=2), file=f)
    display(results)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, ArithmeticError, TypeError, IndexError) as e:
        raise SystemExit("Inconclusive: " + str(e))
