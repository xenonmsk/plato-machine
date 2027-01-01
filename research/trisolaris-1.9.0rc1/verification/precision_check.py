"""Cross-check initial data in Cartesian coordinates at two working precisions."""

import argparse
import csv
import json
import math
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, localcontext
from hashlib import sha256
from pathlib import Path

from catalogue import unique_object

D = Decimal
BIN = Path(__file__).resolve().parent / "build" / "cartesian"
CREDIT = "AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def number(x):
    require(type(x) in (int, str, D), "Use decimal numbers or strings")
    a = D(x)
    require(a.is_finite() and -400 <= a.adjusted() <= 100, "Invalid decimal range")
    return a


def vectors(q):
    require(
        type(q) is list and len(q) == 3 and all(type(p) is list and len(p) == 2 for p in q),
        "Expected three planar vectors",
    )
    return [number(x) for p in q for x in p]


def distance(q, i, j):
    return sum((q[2 * i + k] - q[2 * j + k]) ** 2 for k in range(2)).sqrt()


def read_initial(record):
    """Read only the initial state. Do not infer a period from an identifier."""
    require(isinstance(record, dict), "Expected a JSON object")
    common = {"id", "masses", "G", "T", "T_free", "T_star", "Ts", "energy"}
    table = {"row", "phase", "symmetry", "body_order", "reflect_y"} | {
        f"{k}_{s}" for k in ("x", "y", "T_free", "T_star") for s in ("places", "significant")
    }
    require(number(record.get("G", 1)) == 1, "Unit gravitational constant required")
    require(
        isinstance(record.get("masses", []), list)
        and [number(x) for x in record.get("masses", [1, 1, 1])] == [1, 1, 1],
        "Unit masses required",
    )
    require(("T" in record) != ("T_free" in record), "Supply exactly one of T and T_free")
    T = number(record.get("T", record.get("T_free")))
    require(T > 0, "Invalid period")
    if "x" in record:
        accepted = common | table | {"x", "y"}
        q = [D("-0.5"), D(0), D("0.5"), D(0), number(record["x"]), number(record["y"])]
        v = [D(0)] * 6
        mode = "brake"
    elif "vx" in record:
        accepted = common | {"vx", "vy"}
        q = list(map(D, [-1, 0, 1, 0, 0, 0]))
        x, y = number(record["vx"]), number(record["vy"])
        v = [x, y, x, y, -2 * x, -2 * y]
        mode = "euler"
    else:
        accepted = common | {"q0", "v0"}
        q = vectors(record["q0"])
        v = vectors(record.get("v0", [[0, 0]] * 3))
        mode = "return" if any(v) else "brake"
    require(not (record.keys() - accepted), "Unknown or ambiguous input fields")
    centre = [sum(q[j::2]) / 3 for j in range(2)]
    q = [x - centre[k % 2] for k, x in enumerate(q)]
    sides = [distance(q, i, (i + 1) % 3) for i in range(3)]
    require(min(sides) > 0, "Initial collision")
    scale = sum(1 / s for s in sides) - sum(x * x for x in v) / 2
    require(scale > 0, "A bound orbit requires negative energy")
    velocity = scale.sqrt()
    ts = T * scale * velocity
    require(D("1e-4") < ts < D("1e6"), "Invariant period outside numerical work range")
    if "energy" in record:
        require(abs(number(record["energy"]) / scale + 1) < D("1e-10"), "Inconsistent energy")
    for name in ("T_star", "Ts"):
        if name in record:
            require(
                abs(number(record[name]) / ts - 1) < D("1e-10"), "Inconsistent invariant period"
            )
    state = [x * scale for x in q] + [x / velocity for x in v]
    require(
        max(abs(sum(state[6 + j :: 2])) for j in range(2)) < D("1e-12"),
        "Total momentum must vanish",
    )
    divisor = {"brake": 2, "euler": 4, "return": 1}[mode]
    return mode, state, ts, ts / divisor


def integrate(state, duration, digits, factor, limit, parts=12):
    if not BIN.is_file():
        raise FileNotFoundError("Run bash verification/build.sh --cartesian-only first")
    bits = math.ceil(digits * math.log2(10)) + 48
    n = math.ceil(1.35 * digits) + 14
    S = 1 << bits
    args = [bits, n, factor, limit, parts, round(duration * S), *[round(x * S) for x in state]]
    run = subprocess.run(
        [str(BIN)], input=" ".join(map(str, args)) + "\n", text=True, capture_output=True
    )
    require(run.returncode == 0, run.stderr.strip() or "Cartesian integration failed")
    rows = run.stdout.splitlines()
    require(len(rows) == parts + 1, "Wrong mesh dimensions")
    mesh = [[D(int(x)) / S for x in line.split()] for line in rows[:-1]]
    require(all(len(r) == 12 for r in mesh), "Wrong state dimensions")
    steps, minimum, initial, drift, angular, momentum = map(int, rows[-1].split())
    require(
        steps > 0 and minimum > 0 and min(drift, angular, momentum) >= 0,
        "Invalid mesh diagnostics",
    )
    return mesh, dict(
        working_digits=digits,
        fractional_bits=bits,
        order=n,
        step_factor=factor,
        steps=steps,
        sampled_clearance=D(minimum) / S,
        energy_error=(abs(initial + S) + drift) / D(S),
        angular_momentum_drift=D(angular) / S,
        momentum_error=D(momentum) / S,
    )


def difference(first, second):
    return max(abs(a - b) for a, b in zip(first, second, strict=True))


def check(record, digits, required, limit, workers):
    require(24 <= digits <= 300 and 4 <= required <= digits - 8, "Invalid requested precision")
    require(1 <= limit <= 200000 and workers in (1, 2), "Invalid limit or worker count")
    with localcontext() as ctx:
        ctx.prec = digits + 65
        mode, state, ts, duration = read_initial(record)
        tolerance = D(10) ** (-required)

        def job(params):
            with localcontext(ctx):
                return integrate(state, duration, *params, limit)

        with ThreadPoolExecutor(workers) as pool:
            (lo, a), (hi, b) = pool.map(job, [(digits, 0.115), (digits + 24, 0.091)])
        mesh_error = max(difference(u, v) for u, v in zip(lo, hi, strict=True))

        def residual(row):
            return difference(row, state) if mode == "return" else max(map(abs, row[6:]))

        def dilation(y):
            return sum(x * v for x, v in zip(y[:6], y[6:], strict=True))

        # At unit negative energy D' = K - 1. A near-zero duration can
        # make the endpoint residual tiny without giving a periodic motion.
        for mesh, report in ((lo, a), (hi, b)):
            report["virial_error"] = abs(dilation(mesh[-1]) - dilation(state)) / duration
        failures = []
        if max(a["virial_error"], b["virial_error"]) > tolerance:
            failures.append("virial_error")
        if max(residual(lo[-1]), residual(hi[-1])) > tolerance:
            failures.append("return_error" if mode == "return" else "brake_speed")
        if mesh_error > tolerance / 10:
            failures.append("precision_disagreement")
        for key in ("energy_error", "angular_momentum_drift", "momentum_error"):
            if max(a[key], b[key]) > tolerance / 10:
                failures.append(key)
        if min(a["sampled_clearance"], b["sampled_clearance"]) <= tolerance:
            failures.append("unresolved_separation")
        warnings = []
        for divisor in (2, 3, 4, 6, 12):
            if residual(hi[12 // divisor - 1]) <= tolerance:
                warnings.append(f"possible_repetition_{divisor}")
        return dict(
            status="numerical",
            passed=not failures,
            mode=mode,
            reasons=failures,
            warnings=warnings,
            units="E=-1",
            T_star=ts,
            required_digits=required,
            residuals=[residual(lo[-1]), residual(hi[-1])],
            mesh_disagreement=mesh_error,
            end_state=hi[-1],
            runs=[a, b],
        )


def read_input(path, row):
    if path.suffix.lower() == ".csv":
        require(row is not None, "Select a CSV data row with --row")
        with path.open(encoding="utf-8-sig", newline="") as source:
            records = csv.DictReader(source, strict=True)
            fields = records.fieldnames
            require(fields and len(set(fields)) == len(fields), "Invalid CSV header")
            record = next((d for i, d in enumerate(records, 1) if i == row), None)
            require(
                record is not None and None not in record and None not in record.values(),
                "Missing or malformed CSV row",
            )
            return record, json.dumps(record, sort_keys=True, separators=(",", ":")).encode()
    if row is None:
        data = path.read_bytes().strip()
    else:
        with path.open("rb") as f:
            data = next((s.strip() for i, s in enumerate(f, 1) if i == row), b"")
    return json.loads(data, object_pairs_hook=unique_object, parse_float=D), data


def main():
    ap = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    ap.add_argument("input", type=Path)
    ap.add_argument("--row", type=int, help="One-based CSV data row or JSONL physical line")
    ap.add_argument("--digits", type=int, default=44, help="Lower working precision, 24 to 300")
    ap.add_argument(
        "--require", type=int, default=10, help="Requested residual exponent in energy units"
    )
    ap.add_argument("--max-steps", type=int, default=12000, help="Step budget per run")
    ap.add_argument("--workers", choices=(1, 2), type=int, default=2)
    ap.add_argument("-o", "--output", type=Path)
    args = ap.parse_args()
    if args.output and args.output.exists():
        raise FileExistsError("Choose a new output path")
    record, source = read_input(args.input, args.row)
    report = check(record, args.digits, args.require, args.max_steps, args.workers)
    report["input_sha256"] = sha256(source).hexdigest()
    data = json.dumps(report, default=str, allow_nan=False)
    if args.output:
        with args.output.open("x", encoding="utf-8") as f:
            print(data, file=f)
    else:
        print(data)
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ArithmeticError, ValueError, TypeError, KeyError, csv.Error) as exc:
        raise SystemExit(f"Inconclusive: {exc}") from exc
