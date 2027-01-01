"""Audit timed solutions from scratch in Cartesian coordinates after the clocks stop.

The optional local reference table is used only for identification. It cannot
supply missing results, refine inputs or turn a failed check into a pass.
"""

import argparse
import hashlib
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal as D
from decimal import localcontext
from pathlib import Path

from score import check, score

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "verification"))
from precision_check import integrate


def control(root):
    with localcontext() as ctx:
        ctx.prec = 132
        x, y, T = [D(root[k]) for k in ("vx", "vy", "T")]
        E = D("2.5") - 3 * (x * x + y * y)
        initial = list(map(D, [-1, 0, 1, 0, 0, 0])) + [x, y, x, y, -2 * x, -2 * y]
        rows = []
        try:
            for digits, factor in ((52, 0.108), (76, 0.086)):
                mesh, m = integrate(initial, T, digits, factor, 30000)
                err = sum((a - b) ** 2 for a, b in zip(initial, mesh[-1], strict=True)).sqrt()
                speed = sum(z * z for z in mesh[2][6:]).sqrt()
                repeat = [
                    n
                    for n in (2, 3, 4, 6, 12)
                    if max(abs(a - b) for a, b in zip(initial, mesh[12 // n - 1], strict=True))
                    < D("1e-12")
                ]
                # The native routine's energy_error includes a unit-energy
                # normalization check. The raw Euler frame generally has E != -1.
                m.pop("energy_error")
                rows.append(dict(closure=err, brake=speed, possible_repeats=repeat, **m))
            agree = all(
                m["closure"] < D("1e-18")
                and m["brake"] < D("1e-32")
                and m["sampled_clearance"] * E > D("1e-9")
                and m["angular_momentum_drift"] < D("1e-24")
                and m["momentum_error"] < D("1e-24")
                and not m["possible_repeats"]
                for m in rows
            )
            return dict(runs=rows, confirmed=agree)
        except (ValueError, ArithmeticError) as exc:
            return dict(runs=rows, confirmed=False, reason=str(exc))


def align(rows, root):
    x, y, t = [D(root[k]) for k in ("vx", "vy", "T")]

    def gap(row):
        a, b, T, _ = row
        return max(abs(a - x), abs(b - y), abs(T / t - 1))

    n, r = min(enumerate(rows, 1), key=lambda a: gap(a[1]))
    return dict(closest=n, gap=str(gap(r)), matched=gap(r) < D("1e-15"))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", type=Path)
    ap.add_argument("-o", "--output", required=True, type=Path)
    ap.add_argument("--reference", type=Path)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    check(1 <= args.workers <= 16, "Worker limit")
    summary, results = score(args.source)
    check(summary["status"] == "complete", "Clocks still running")
    refs = None
    if args.reference:
        refs = [
            tuple(map(D, line.split()))
            for line in args.reference.read_text().splitlines()
            if line.strip()
        ]
        check(bool(refs) and all(len(r) == 4 for r in refs), "Expected four columns")
        summary["reference_sha256"] = hashlib.sha256(args.reference.read_bytes()).hexdigest()
    args.output.mkdir()
    with ThreadPoolExecutor(args.workers) as pool:
        for arm in results:
            checks = []
            with (
                (args.output / f"{arm}-audit.jsonl").open("x") as log,
                (args.output / f"{arm}-seeds.jsonl").open("x") as seeds,
            ):
                for i, (item, out) in enumerate(
                    zip(results[arm], pool.map(control, results[arm]), strict=True), 1
                ):
                    if refs:
                        out["reference"] = align(refs, item)
                    if "hybrid" in results:
                        out["root_sha256"] = hashlib.sha256(
                            json.dumps(item, sort_keys=True).encode()
                        ).hexdigest()
                    out["index"] = i
                    checks.append(out)
                    print(json.dumps(out, allow_nan=False, default=str), file=log, flush=True)
                    if out["confirmed"]:
                        seed = {
                            k: v for k, v in item.items() if k in ("vx", "vy", "T", "T_star")
                        }
                        print(json.dumps(seed), file=seeds, flush=True)
            data = summary["by_time"][arm]
            data["audit_confirmed"] = sum(c["confirmed"] for c in checks)
            if refs:
                data["matched_printed"] = sum(
                    c["confirmed"] and c["reference"]["matched"] for c in checks
                )
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
