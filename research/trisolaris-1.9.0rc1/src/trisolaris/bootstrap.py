"""Numerical search for symmetric Euler starts without an input period."""

from __future__ import annotations

import ctypes
import functools
import hashlib
import json
import math
import platform
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import islice, product
from numbers import Real
from pathlib import Path

import numpy as np
import scipy

from . import diagnostics
from ._native import ConvergenceError, _compile

_FAILURES = (
    "",
    "time_limit",
    "unresolved_step",
    "unresolved_maximum",
    "small_clearance",
    "step_limit",
)
_MAX_PEAKS = 64


@functools.lru_cache(maxsize=2)
def _kernel(compensated):
    fn = _compile("_maxima.cpp", includes=("_flight.cpp",), compensated=compensated).maxima
    fn.argtypes = [ctypes.c_double] * 3 + [ctypes.c_int, ctypes.c_void_p]
    fn.restype = ctypes.c_int
    return fn


def _scale(velocity):
    x, y = velocity
    return 2.5 - 3 * (x * x + y * y)


def _events(velocity, horizon, count, *, compensated=False):
    """Return all usable maxima up to count and a reason for any shortfall."""
    if min(velocity) <= 1e-8 or max(velocity) >= 1 or _scale(velocity) <= 1e-7:
        return (), "outside_velocity_domain"
    out = np.zeros((count, 14))
    status = _kernel(compensated)(*velocity, horizon, count, out.ctypes.data)
    rows = out[out[:, 0] > 0]
    if not np.isfinite(rows).all():
        return (), "nonfinite_event"
    return rows, _FAILURES[status]


def _residual(velocity, row):
    """Differentiate the six Cartesian velocities in units with energy -1."""
    scale = _scale(velocity)
    pair = row[2:].reshape(4, 3)
    system = np.vstack((pair, -pair[:2] - pair[2:])) / math.sqrt(scale)
    # E varies with the Euler velocity. Include the derivative of 1/sqrt(-E).
    system[:, 1:] += system[:, :1] * (3 * velocity / scale)
    return system[:, 0], system[:, 1:]


def _linearize(velocity, row, info):
    residual, jacobian = _residual(velocity, row)
    step, _, rank, singular = np.linalg.lstsq(jacobian, residual, rcond=1e-10)
    if rank != 2 or not np.isfinite(step).all():
        raise ConvergenceError("singular_velocity_jacobian")
    norm, size = float(np.linalg.norm(residual)), float(np.linalg.norm(step))
    if not math.isfinite(norm + size):
        raise ConvergenceError("nonfinite_correction")
    info.update(
        time=float(row[0]),
        scaled_speed=norm,
        condition=float(singular[0] / singular[1]),
        correction=size,
        sampled_clearance=float(row[1]),
    )
    return norm, size, step


def _polish(start, velocity, horizon, peak, info):
    """Reintegrate the entire orbit with compensated arithmetic near a root."""
    for iteration in range(4):
        rows, reason = _events(velocity, horizon, peak, compensated=True)
        if len(rows) != peak:
            raise ConvergenceError(reason)
        norm, size, step = _linearize(velocity, rows[-1], info)
        info.update(
            polish_iterations=iteration, displacement=float(np.linalg.norm(velocity - start))
        )
        if norm <= 1e-10 and size <= 4e-16:
            if any(np.linalg.norm(_residual(velocity, row)[0]) < 1e-6 for row in rows[:-1]):
                raise ConvergenceError("earlier_brake")
            return velocity, float(rows[-1, 0])
        if size > 1e-5 or np.linalg.norm(velocity - step - start) > 0.06:
            raise ConvergenceError("polish_displacement")
        velocity = velocity - step
    raise ConvergenceError("unresolved_polish")


def _correct(start, horizon, rows, info):
    """Keep the index of the maximum fixed while reducing the velocity norm."""
    peak = len(rows)
    velocity = start
    for iteration in range(13):
        norm, size, step = _linearize(velocity, rows[-1], info)
        info.update(iterations=iteration, displacement=float(np.linalg.norm(velocity - start)))
        if norm <= 1e-7 and size <= 1e-7:
            return _polish(start, velocity, horizon, peak, info)
        if iteration == 12:
            raise ConvergenceError("iteration_limit")
        if size > 0.02:
            step *= 0.02 / size
        for backtrack in range(7):
            fraction = 2.0 ** (-backtrack)
            trial = velocity - fraction * step
            if np.linalg.norm(trial - start) > 0.06:
                continue
            new, _ = _events(trial, horizon, peak)
            if len(new) < peak:
                continue
            error = np.linalg.norm(_residual(trial, new[-1])[0])
            if error < (1 - 1e-4 * fraction) * norm:
                velocity, rows = trial, new
                break
        else:
            raise ConvergenceError("no_descent")


def _attempt(start, horizon, rows, label):
    info = dict(initial_time=float(rows[-1, 0]))
    try:
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            velocity, time = _correct(start, horizon, rows, info)
    except ConvergenceError as exc:
        return dict(status="rejected", reason=str(exc), correction=info)
    except (ArithmeticError, np.linalg.LinAlgError):
        return dict(status="rejected", reason="numerical_failure")
    seed = dict(id=label, vx=float(velocity[0]), vy=float(velocity[1]), T=4 * time)
    report = diagnostics.verify_orbit(seed)
    result = dict(seed=seed, correction=info, diagnostics=report)
    if not report["passed"] or report.get("closure") != "quarter_brake":
        return dict(result, status="rejected", reason="independent_check")
    if report["warnings"]:
        return dict(result, status="rejected", reason="possible_repetition")
    return dict(result, status="retained")


def _positive(value, name):
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"{name} must be a positive number.")
    try:
        x = float(value)
    except OverflowError as exc:
        raise ValueError(f"Invalid {name}.") from exc
    if not math.isfinite(x) or x <= 0:
        raise ValueError(f"{name} must be positive and finite.")
    return x


def _count(value, name, limit):
    if type(value) is not int or not 1 <= value <= limit:
        raise ValueError(f"{name} must be an integer from 1 to {limit}.")


def correct_seed(vx: float, vy: float, *, max_time: float, peak: int = 1) -> dict:
    """Correct one Euler velocity guess at the selected inertia maximum.

    max_time bounds the search from the Euler start to the brake. A successful
    result contains vx, vy, T and an identifier for use as a numerical seed.
    """
    _count(peak, "peak", _MAX_PEAKS)
    start = np.array([_positive(vx, "vx"), _positive(vy, "vy")])
    horizon = _positive(max_time, "max_time")
    rows, reason = _events(start, horizon, peak)
    if len(rows) != peak:
        raise ConvergenceError(reason)
    result = _attempt(start, horizon, rows, f"B{peak}_{vx}_{vy}")
    if result["status"] != "retained":
        raise ConvergenceError(result["reason"])
    return result["seed"]


def add_command(commands):
    parser = commands.add_parser(
        "bootstrap",
        help="Find symmetric Euler seeds from velocity guesses without a period.",
        description="Search a point or velocity grid for simultaneous rest at an inertia maximum.",
        epilog="AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2",
    )
    for axis in ("vx", "vy"):
        parser.add_argument(
            "--" + axis,
            nargs="+",
            type=float,
            required=True,
            metavar="VALUE",
            help="One positive component or two increasing bounds.",
        )
    parser.add_argument(
        "--grid",
        type=int,
        nargs=2,
        default=(1, 1),
        metavar=("NX", "NY"),
        help="Numbers of points on the two axes, including endpoints.",
    )
    parser.add_argument(
        "--max-time",
        type=float,
        required=True,
        help="Maximum time from the Euler section to a brake.",
    )
    parser.add_argument(
        "--peaks",
        type=int,
        default=1,
        help="Try this many successive inertia maxima per grid point (1–64).",
    )
    parser.add_argument("--workers", type=int, default=1, help="Grid threads (1–64).")
    parser.add_argument("-o", "--output", type=Path, required=True, help="New run directory.")


def _axis(bounds, n, name):
    _count(n, "grid size", 10000)
    values = [_positive(value, name) for value in bounds]
    if n == 1 and len(values) == 1:
        return values
    if n == 1 or len(values) != 2 or values[0] >= values[1]:
        raise ValueError(f"For {name} use one value or two increasing bounds with --grid.")
    return np.linspace(*values, n).tolist()


def _cell(index, guess, horizon, count):
    start = np.array(guess)
    rows, reason = _events(start, horizon, count)
    for peak in range(1, count + 1):
        if peak <= len(rows):
            result = _attempt(start, horizon, rows[:peak], f"B{index}_{peak}")
        else:
            result = dict(status="rejected", reason=reason)
        yield dict(index=index, guess=guess, peak=peak, **result)


def _attempts(xs, ys, args):
    def cell(item):
        return list(_cell(*item, args.max_time, args.peaks))

    work = enumerate(product(xs, ys), 1)
    if args.workers == 1:
        for item in work:
            yield from cell(item)
    else:
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            while batch := list(islice(work, 4 * args.workers)):
                for results in pool.map(cell, batch):
                    yield from results


def _match(row, kept):
    """Collapse repeated numerical roots within a run. No catalogue comparison."""
    seed = row["seed"]
    check = row["diagnostics"]
    for previous in kept:
        before = previous["seed"]
        if max(abs(seed[key] - before[key]) for key in ("vx", "vy")) > 1e-8:
            continue
        other = previous["diagnostics"]
        if not math.isclose(check["T_star"], other["T_star"], rel_tol=1e-7):
            continue
        if np.allclose(check["shapes"], other["shapes"], rtol=0, atol=1e-7):
            return before["id"]
    return None


def _manifest(args):
    names = ("bootstrap.py", "_maxima.cpp", "_flight.cpp", "_native.py", "diagnostics.py")
    hashes = {
        name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
        for name in names
    }
    return dict(
        status="numerical",
        vx=args.vx,
        vy=args.vy,
        grid=args.grid,
        max_time=args.max_time,
        peaks=args.peaks,
        workers=args.workers,
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        source_sha256=hashes,
    )


def _json(row):
    return json.dumps(row, allow_nan=False, sort_keys=True) + "\n"


def run(args):
    """Write a bounded grid experiment in deterministic order."""
    xs = _axis(args.vx, args.grid[0], "vx")
    ys = _axis(args.vy, args.grid[1], "vy")
    _positive(args.max_time, "max_time")
    _count(args.peaks, "peaks", _MAX_PEAKS)
    _count(args.workers, "workers", 64)
    _count(len(xs) * len(ys), "number of grid points", 10000)
    _kernel(False)
    _kernel(True)
    folder = args.output
    folder.mkdir()
    (folder / "manifest.json").write_text(_json(_manifest(args)), encoding="utf-8")
    results, reasons = Counter(), Counter()
    kept = []
    with (
        (folder / "attempts.jsonl").open("x", encoding="utf-8") as journal,
        (folder / "seeds.jsonl").open("x", encoding="utf-8") as seeds,
    ):
        for row in _attempts(xs, ys, args):
            if row["status"] == "retained":
                match = _match(row, kept)
                if match:
                    row.update(status="near_duplicate", matches=match)
                else:
                    kept.append(row)
                    seeds.write(_json(row["seed"]))
                    seeds.flush()
            else:
                reasons[row["reason"]] += 1
            results[row["status"]] += 1
            journal.write(_json(row))
            journal.flush()
    summary = dict(
        status="numerical",
        points=len(xs) * len(ys),
        attempts=sum(results.values()),
        retained=len(kept),
        near_duplicates=results["near_duplicate"],
        rejected=results["rejected"],
        reasons=reasons,
    )
    (folder / "summary.json").write_text(_json(summary), encoding="utf-8")
    print(_json(summary), end="")
    return int(not kept)
