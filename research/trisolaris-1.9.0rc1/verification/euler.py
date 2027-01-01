"""Refine a symmetric Euler orbit and estimate its four nontrivial planar multipliers."""

from __future__ import annotations

import argparse
import json
import math
import subprocess
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, localcontext
from hashlib import sha256
from pathlib import Path

from geometry import require
from mpmath import mp
from precision_check import CREDIT, integrate, read_input

EXE = Path(__file__).resolve().parent / "build" / "variations"


def prepare_flow(x, digits, columns, factor, limit):
    bits = math.ceil(digits * math.log2(10)) + 80
    degree = math.ceil(1.27 * digits) + 15
    if not EXE.is_file():
        raise FileNotFoundError("Run bash verification/build.sh --euler-only")
    args = [columns, bits, degree, limit, factor, *[int(mp.nint(v * (1 << bits))) for v in x]]
    return bits, degree, columns, " ".join(map(str, args)) + "\n"


def integrate_flow(spec):
    # Only the native subprocess runs in a worker. Precision-sensitive mpmath
    # operations remain on the calling thread in their original order.
    return subprocess.run([str(EXE)], input=spec[-1], text=True, capture_output=True)


def decode_flow(spec, proc):
    bits, degree, columns, _ = spec
    require(proc.returncode == 0, proc.stderr.strip() or "Taylor integration failed")
    head, *rows = proc.stdout.splitlines()
    steps, distance, labels = head.split()
    require(
        len(rows) == 8 and all(len(r.split()) == columns for r in rows),
        "Malformed fixed-time output",
    )
    require(labels[0] == "0" and set(labels[1:]) <= set("123"), "Bad crossing labels")
    info = dict(
        steps=int(steps), minimum=float(distance), word=labels[1:], bits=bits, degree=degree
    )
    return mp.matrix(
        [[mp.mpf(int(v)) / (1 << bits) for v in row.split()] for row in rows]
    ), info


def flow(x, digits, columns, factor, limit):
    spec = prepare_flow(x, digits, columns, factor, limit)
    return decode_flow(spec, integrate_flow(spec))


def complete(z):
    return [z[0], z[1], z[2], z[3], -z[0] - z[2], -z[1] - z[3]]


def lengths(q):
    ds = []
    force = [mp.mpf(0)] * 6
    for i in (0, 2, 4):
        j = (i + 2) % 6
        diff = [q[j + k] - q[i + k] for k in (0, 1)]
        d = mp.norm(diff)
        require(d > 0, "Collision at endpoint")
        ds.append(d)
        for k in (0, 1):
            force[i + k] += diff[k] / d**3
            force[j + k] -= diff[k] / d**3
    return sorted(ds), force


def terminal(matrix):
    q = complete(matrix[:4, 0])
    v = mp.matrix(complete(matrix[4:, 0]))
    sides, f = lengths(q)
    if matrix.cols == 1:
        return v, sides, None
    require(matrix.cols == 3, "Expected two velocity derivatives")
    a = complete(matrix[4:, 1])
    b = complete(matrix[4:, 2])
    return v, sides, mp.matrix([[a[i], b[i], f[i]] for i in range(6)])


def normalized(x, sides):
    u, v, t = x
    a, b, c = sides
    px = (b * b - a * a) / (2 * c * c)
    yy = (a / c) ** 2 - (px - mp.mpf("0.5")) ** 2
    energy = mp.mpf("2.5") - 3 * (u * u + v * v)
    require(yy > 0 and energy > 0, "Invalid brake or unbound orbit")
    return dict(
        vx=u,
        vy=v,
        T=4 * t,
        T_star=4 * t * energy ** mp.mpf("1.5"),
        x=px,
        y=mp.sqrt(yy),
        T_free=4 * t / c ** mp.mpf("1.5"),
    )


def refine(x, work, target, step, limit, linearization=None):
    """Use the quarter-period six-velocity equations. Rebuild a stalled Jacobian."""
    last = mp.inf
    path = []
    for _ in range(9):
        m, info = flow(x, work, 3 if linearization is None else 1, step, limit)
        v, sides, der = terminal(m)
        if der is not None:
            linearization = der
        correction, _ = mp.qr_solve(linearization, v)
        residual = mp.norm(v)
        size = mp.norm(correction)
        path.append(
            dict(
                steps=info["steps"],
                columns=m.cols,
                brake=mp.nstr(residual, 9),
                correction=mp.nstr(size, 9),
            )
        )
        if max(residual, size) < mp.power(10, -target):
            return x, linearization, normalized(x, sides), info, path
        require(size < mp.mpf("0.01"), "Not a local seed")
        if size > last / 4 and der is None:
            linearization = None
            continue
        x = x - correction
        last = size
        require(min(x) > 0, "Nonpositive parameter")
    raise ValueError("Correction did not reach the requested precision")


def matrix_error(a):
    return max(abs(a[i, j]) for i in range(a.rows) for j in range(a.cols))


def make_reversals():
    # The last body is minus the sum of the first two. The induced mass
    # matrix on each position/velocity block is [[2I,I],[I,2I]].
    r = mp.eye(8)
    s = mp.zeros(8)
    form = mp.zeros(8)
    for i in range(4):
        r[i + 4, i + 4] = -1
        s[i, i ^ 2] = -1
        s[i + 4, (i ^ 2) + 4] = 1
        for j in (i, i ^ 2):
            a = 2 if i == j else 1
            form[i, j + 4] = a
            form[j + 4, i] = -a
    return r, s, form


def monodromy(A):
    r, s, form = make_reversals()
    defect = matrix_error(A.T * form * A - form)
    W = s * (A**-1) * r * A
    return W * W, defect


def trace(M):
    return sum(M[j, j] for j in range(M.rows))


def spectrum(M):
    # Remove four neutral multipliers in the centre-of-mass frame.
    # x and y are the sums of the two nontrivial reciprocal pairs.
    a = trace(M) - 4
    discriminant = 2 * trace(M * M) - a * a
    root = mp.sqrt(discriminant)
    pair = [(a + root) / 2, (a - root) / 2]
    predicted = 4 + sum(x**3 - 3 * x for x in pair)
    error = abs(trace(M**3) - predicted) / max(1, abs(predicted))
    require(
        min(abs(discriminant), *(abs(abs(x) - 2) for x in pair)) > mp.mpf("1e-22"),
        "Near a multiplier degeneracy",
    )
    values = []
    for x in pair:
        w = mp.sqrt(x * x - 4)
        lead = max((x + w) / 2, (x - w) / 2, key=abs)
        values.extend((lead, 1 / lead))
    if discriminant < 0:
        kind = "loxodromic"
    else:
        kind = ("elliptic-elliptic", "hyperbolic-elliptic", "hyperbolic-hyperbolic")[
            sum(abs(x) > 2 for x in pair)
        ]
    return values, kind, mp.log(max(map(abs, values))), error


def compare_values(first, second):
    from itertools import permutations

    return min(
        max(abs(a / b - 1) for a, b in zip(first, choice, strict=True))
        for choice in permutations(second)
    )


def stability(x, digits, limit, direct=False, prepared=()):
    old = None
    runs = []
    for k, extra in enumerate((26, 52, 84, 120)):
        work = digits + extra
        if k < len(prepared):
            spec, job = prepared[k]
            A, info = decode_flow(spec, job.result())
        else:
            A, info = flow(x, work, 9, 0.108 if k % 2 == 0 else 0.093, limit)
        M, sd = monodromy(A[:, 1:])
        vals, kind, growth, trace_error = spectrum(M)
        endpoint = mp.norm(complete(A[4:, 0]))
        delta = compare_values(vals, old) if old else mp.inf
        runs.append(
            dict(
                precision=work,
                symplectic_defect=mp.nstr(sd, 9),
                brake=mp.nstr(endpoint, 9),
                third_trace_disagreement=mp.nstr(trace_error, 9),
                change=None if not old else mp.nstr(delta, 9),
            )
        )
        if old and max(delta, trace_error, sd, endpoint) < mp.power(10, -digits - 3):
            report = dict(
                classification=kind,
                log_spectral_radius=mp.nstr(growth, digits),
                runs=runs,
                multipliers=[
                    [mp.nstr(mp.re(z), digits), mp.nstr(mp.im(z), digits)] for z in vals
                ],
            )
            if direct:
                whole = mp.matrix([x[0], x[1], 4 * x[2]])
                F, _ = flow(whole, work, 9, 0.096, limit)
                err = matrix_error(F[:, 1:] - M) / max(1, matrix_error(M))
                require(
                    err < mp.power(10, -digits), "Monodromy disagrees with direct integration"
                )
                report["full_matrix_disagreement"] = mp.nstr(err, 10)
            return report
        old = vals
    raise ValueError("Unable to resolve the stability spectrum at requested precision")


def full_check(x, work, target, limit):
    """Integrate all three labels for a complete physical period without the chart."""
    with localcontext() as ctx:
        ctx.prec = work + 60
        u, v, t = (Decimal(mp.nstr(w, ctx.prec)) for w in x)
        q = list(map(Decimal, [-1, 0, 1, 0, 0, 0]))
        initial = q + [u, v, u, v, -2 * u, -2 * v]
        states, metrics = integrate(initial, 4 * t, work, 0.095, limit)
        error = max(abs(a - b) for a, b in zip(initial, states[-1], strict=True))
        require(error < Decimal(10) ** (-target), "Full labelled return unresolved")
        # Quarter-period and three-quarter-period stops must both occur.
        brake = max(abs(z) for i in (2, 8) for z in states[i][6:])
        require(brake < Decimal(10) ** (-target), "Quarter-period brake unresolved")
        repeat = [
            j
            for j in (2, 3, 4, 6, 12)
            if max(abs(a - b) for a, b in zip(initial, states[12 // j - 1], strict=True))
            < Decimal("1e-12")
        ]
        require(not repeat, "Possible shorter labelled return")
        return dict(
            working_digits=work,
            steps=metrics["steps"],
            sampled_clearance=str(metrics["sampled_clearance"]),
            closure=str(error),
            brake=str(brake),
        )


def analyze(record, digits, stability_digits, limit, direct, workers=1):
    require(type(workers) is int and 1 <= workers <= 3, "Use one to three native workers")
    require(type(record) is dict and {"vx", "vy", "T"} <= record.keys(), "Supply an Euler seed")
    require(
        not (record.keys() - {"id", "masses", "vx", "vy", "T", "T_star", "Ts"}),
        "Unexpected seed field",
    )
    require(
        record.get("masses", [1] * 3) == [1] * 3
        and all(type(w) in (int, Decimal) for w in record.get("masses", [1] * 3)),
        "Unit masses required",
    )
    require(
        20 <= digits <= 150
        and (stability_digits == 0 or 6 <= stability_digits <= min(digits - 5, 40)),
        "Invalid precision settings",
    )
    require(1 <= limit <= 200000, "Invalid step budget")
    require(not direct or stability_digits > 0, "Request a spectrum with --stability-digits")
    with mp.workdps(max(205, digits + 96)):
        x = mp.matrix([mp.mpf(str(record[k])) for k in ("vx", "vy", "T")])
        require(all(mp.isfinite(z) and z > 0 for z in x), "Nonpositive Euler input")
        scale = mp.mpf("2.5") - 3 * (x[0] ** 2 + x[1] ** 2)
        require(
            scale > 0 and 1 < x[2] * scale ** mp.mpf("1.5") < 10000, "Unbound or invalid period"
        )
        for field in ("T_star", "Ts"):
            if field in record:
                stated = mp.mpf(str(record[field]))
                require(
                    abs(stated / (x[2] * scale ** mp.mpf("1.5")) - 1) < mp.mpf("1e-8"),
                    "Inconsistent invariant period",
                )
        x[2] /= 4
        source = x.copy()
        x, J, _, _, init = refine(x, 46, 24, 0.11, limit)
        x, J, low, first, run1 = refine(x, digits + 20, digits + 8, 0.103, limit, J)
        x, J, high, second, run2 = refine(x, digits + 48, digits + 18, 0.089, limit, J)
        require(mp.norm(x - source) < mp.mpf("0.01"), "Too far from the supplied seed")
        require(first["word"] == second["word"], "Inconsistent sampled crossing sequence")
        values = {k: mp.nstr(v, digits, strip_zeros=False) for k, v in high.items()}
        require(
            values == {k: mp.nstr(v, digits, strip_zeros=False) for k, v in low.items()},
            "Inconsistent decimal rounding",
        )
        half = "3" + second["word"] + second["word"][::-1]
        word = half + half.translate(str.maketrans("12", "21"))
        check_target = min(35, max(10, digits // 3))
        prepared = []
        if stability_digits and workers > 1:
            with ThreadPoolExecutor(max_workers=workers - 1) as pool:
                for extra, factor in ((26, 0.108), (52, 0.093)):
                    spec = prepare_flow(x, stability_digits + extra, 9, factor, limit)
                    prepared.append((spec, pool.submit(integrate_flow, spec)))
                check = full_check(x, digits + 20, check_target, limit)
        else:
            check = full_check(x, digits + 20, check_target, limit)
        result = dict(
            status="numerical",
            matched_significant_digits=digits,
            parameters=values,
            sampled_syzygy=word,
            full_return=check,
            corrections=[init, run1, run2],
        )
        if stability_digits:
            result["stability"] = stability(x, stability_digits, limit, direct, prepared)
        return result


def main():
    ap = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    ap.add_argument("input", type=Path)
    ap.add_argument("--row", type=int)
    ap.add_argument("--digits", default=100, type=int)
    ap.add_argument("--stability-digits", default=0, type=int)
    ap.add_argument("--full-matrix", action="store_true")
    ap.add_argument(
        "--workers",
        type=int,
        choices=(1, 2, 3),
        default=1,
        help="Parallel full return and tangent integrations",
    )
    ap.add_argument("--max-steps", type=int, default=30000)
    ap.add_argument("-o", "--output", type=Path)
    args = ap.parse_args()
    if args.output and args.output.exists():
        raise FileExistsError("Choose a new output path")
    record, source = read_input(args.input, args.row)
    report = analyze(
        record,
        args.digits,
        args.stability_digits,
        args.max_steps,
        args.full_matrix,
        args.workers,
    )
    report["input_sha256"] = sha256(source).hexdigest()
    text = json.dumps(report, allow_nan=False, indent=2)
    if args.output:
        with args.output.open("x", encoding="utf-8") as f:
            print(text, file=f)
    else:
        print(text)


if __name__ == "__main__":
    try:
        main()
    except (ArithmeticError, ValueError, KeyError, IndexError, TypeError, OSError) as e:
        raise SystemExit(f"Inconclusive: {e}") from e
