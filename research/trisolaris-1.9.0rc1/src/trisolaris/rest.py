"""Numerical shooting from rest triangles, including unequal positive masses.

The labelled base edge has unit length. See docs/rest.md for time and
amplitude conventions, sampling limitations and the validation protocol.
AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2
"""

from __future__ import annotations

import argparse
import ctypes
import functools
import json
import math
from collections import Counter
from decimal import Decimal, InvalidOperation, localcontext
from itertools import product
from pathlib import Path

import numpy as np

from ._native import BuildError, ConvergenceError, _compile

UNIT = (1.0, 1.0, 1.0)
_FAILURES = (
    "",
    "time_limit",
    "unresolved_step",
    "close_or_nonfinite",
    "unresolved_maximum",
    "step_limit",
    "crossing_limit",
)


def _check(condition, message):
    if not condition:
        raise ConvergenceError(message)


def _number(x):
    if isinstance(x, (bool, np.bool_)) or not isinstance(
        x, (int, float, str, Decimal, np.integer, np.floating)
    ):
        raise ValueError("Expected a finite real number")
    try:
        v = float(x)
    except (ValueError, OverflowError) as exc:
        raise ValueError("Expected a finite real number") from exc
    if not math.isfinite(v):
        raise ValueError("Expected a finite real number")
    return v


def _count(value, limit, minimum=1):
    if type(value) is not int or not minimum <= value <= limit:
        raise ValueError(f"Expected an integer between {minimum} and {limit}")
    return value


def _masses(weights):
    if not isinstance(weights, (list, tuple, np.ndarray)) or np.shape(weights) != (3,):
        raise ValueError("Supply the three labelled masses")
    m = np.array([_number(a) for a in weights])
    if min(m) <= 0 or not math.isfinite(sum(map(float, m))):
        raise ValueError("Each mass must be positive and their sum finite")
    product_scale = float(max(m)) * float(max(m))
    if not (math.isfinite(product_scale) and float(min(m)) * float(min(m)) > 0):
        raise ValueError("Mass products exceed the floating-point range")
    return m


def _shape(x, y):
    x, y = _number(x), _number(y)
    if y <= 0:
        raise ValueError("The third vertex must be above the base")
    if min(math.hypot(x - 0.5, y), math.hypot(x + 0.5, y)) <= 1e-7:
        raise ValueError("Initial separation below the numerical cutoff")
    return np.array([x, y, 0.0, 0.0])


def _options(masses, max_time, radius):
    m = _masses(masses)
    h, r = _number(max_time), _number(radius)
    if h <= 0 or r <= 0:
        raise ValueError("Use positive max_time and radius")
    return m, h, r


@functools.lru_cache(maxsize=3)
def _solver(compensated, values_only):
    fn = _compile(
        "_rest.cpp",
        includes=("_flight.cpp",),
        compensated=compensated,
        samples_only=values_only,
    ).rest_flight
    p, d, i = ctypes.c_void_p, ctypes.c_double, ctypes.c_int
    fn.argtypes = [p, p, i, d, d, d, p, p, i]
    fn.restype = i
    return fn


def _flight(p, mass, peak, end, *, tail=0.0, compensated=False, safety=1.0, letters=False):
    """Rows contain time hi/lo, checks, step count, q, v, dv/d(x,y) and q−q0."""
    p = np.require(p, dtype=np.float64, requirements=["C", "A"])
    mass = np.require(mass, dtype=np.float64, requirements=["C", "A"])
    _count(peak, 64, 0)
    if (
        p.shape != (4,)
        or mass.shape != (3,)
        or not np.isfinite(p).all()
        or not np.isfinite(mass).all()
        or not math.isfinite(end)
        or end <= 0
        or not math.isfinite(tail)
        or not 0 < safety <= 1
    ):
        raise ValueError("Invalid launch")
    out = np.zeros((max(1, peak), 36))
    word = np.zeros(4096, dtype=np.uint8) if letters else None
    code = _solver(compensated, peak == 0)(
        p.ctypes.data,
        mass.ctypes.data,
        peak,
        end,
        tail,
        safety,
        out.ctypes.data,
        word.ctypes.data if letters else None,
        len(word) if letters else 0,
    )
    rows = out[out[:, 0] > 0]
    _check(np.isfinite(rows).all(), "nonfinite_section")
    symbols = word.tobytes().rstrip(b"\x00").decode("ascii") if letters else ""
    return rows, _FAILURES[code], symbols


def _norm(values):
    return float(np.linalg.norm(values.reshape(3, 2), axis=1).max())


def _step(p, change):
    q = p.copy()
    for i in range(2):
        terms = (float(p[i]), float(p[i + 2]), -float(change[i]))
        q[i] = math.fsum(terms)
        q[i + 2] = math.fsum((*terms, -q[i]))
    return q


def _pair(x):
    """Split a decimal input without first discarding its low part."""
    hi = _number(x)
    try:
        d = Decimal(x) if isinstance(x, (Decimal, str)) else Decimal.from_float(hi)
        lo = float(d - Decimal.from_float(hi))
    except (InvalidOperation, ValueError, OverflowError) as exc:
        raise ValueError("Invalid decimal") from exc
    return hi, lo


def _digits(hi, lo):
    with localcontext() as ctx:
        ctx.prec = 35
        return str(Decimal.from_float(float(hi)) + Decimal.from_float(float(lo)))


def _geometry(x, y, m):
    edges = (math.hypot(x - 0.5, y), math.hypot(x + 0.5, y), 1.0)
    return sum(float(m[(i + 1) % 3]) * float(m[(i + 2) % 3]) / r for i, r in enumerate(edges))


def _sides(q):
    edges = sorted(float(np.linalg.norm(q[i] - q[(i + 1) % 3])) for i in range(3))
    return [s / edges[2] for s in edges[:2]]


def _record(p, m, time, peak):
    """Read two fresh trajectories. The second evolves all the way to T."""
    t, lo = time
    unit = math.sqrt(sum(map(float, m)) / 3)
    _check(unit > 0 and t > 0, "invalid_scale")
    events, reason, _ = _flight(p, m, peak, t * 0.55, compensated=True, safety=0.83)
    _check(len(events) == peak, reason)
    _check(abs(2 * events[-1, 0] / t - 1) < 1e-10, "different_maximum")
    for earlier in events[:-1]:
        _check(_norm(earlier[12:18]) > 1e-7 * unit, "earlier_brake")
    brake, reason, word = _flight(
        p, m, 0, t / 2, tail=lo / 2, compensated=True, safety=0.83, letters=True
    )
    _check(len(brake) == 1, reason)
    full, reason, cycle = _flight(
        p, m, 0, t, tail=lo, compensated=True, safety=0.71, letters=True
    )
    _check(len(full) == 1, reason)
    a, b = brake[0], full[0]
    raw = np.array([[-0.5, 0.0], [0.5, 0.0], p[:2]])
    stop = a[6:12].reshape(3, 2)
    u, v = stop[1] - stop[0], stop[2] - stop[0]
    _check(abs(u[0] * v[1] - u[1] * v[0]) > 1e-11, "unresolved_brake_triangle")
    speed = _norm(a[12:18]) / unit
    position = _norm(b[30:36])
    velocity = _norm(b[12:18]) / unit
    drift = max(float(a[3]), float(b[3]))
    angular = max(float(a[4]), float(b[4])) / unit**3
    _check(speed < 1e-12, "brake_residual")
    _check(max(position, velocity) < 1e-9, "labelled_return")
    _check(drift < 1e-13 and angular < 1e-13, "conservation")
    _check(word and cycle == word + word[::-1], "crossing_mismatch")
    energy = -_geometry(p[0], p[1], m)
    scaled = t * abs(energy) ** 1.5
    _check(math.isfinite(scaled) and scaled > 0, "period_range")
    return dict(
        status="numerical",
        peak=peak,
        release=dict(
            x=_digits(p[0], p[2]),
            y=_digits(p[1], p[3]),
            T=_digits(t, lo),
            masses=m.tolist(),
            G=1,
        ),
        opposite=stop.tolist(),
        energy=energy,
        T_star=float(scaled),
        half_word=word,
        shapes=[_sides(raw), _sides(stop)],
        checks=dict(
            brake_speed=speed,
            position_return=position,
            velocity_return=velocity,
            relative_energy_drift=drift,
            angular_momentum_drift=angular,
            sampled_clearance=min(float(a[2]), float(b[2])),
            half_steps=int(a[5]),
            full_steps=int(b[5]),
        ),
    )


def _launch(release):
    if (
        not isinstance(release, dict)
        or not {"x", "y", "T"} <= release.keys()
        or set(release) - {"x", "y", "T", "masses", "G"}
        or _number(release.get("G", 1)) != 1
    ):
        raise ValueError("Supply x, y, T and optionally masses and G=1")
    m = _masses(release.get("masses", UNIT))
    p = _shape(release["x"], release["y"])
    return p, m, _pair(release["T"])


def cartesian(release):
    """Re-integrate all three labelled bodies in binary64 with SciPy DOP853."""
    from .rest_cartesian import propagate

    p, m, (period, _) = _launch(release)
    return propagate(float(p[0]), float(p[1]), period, m)


def recheck(release, *, peak=1):
    """Numerically test a fixed release. This never corrects the input."""
    _count(peak, 64)
    p, m, time = _launch(release)
    for d, name in enumerate(("x", "y")):
        p[d], p[d + 2] = _pair(release[name])
    return _record(p, m, time, peak)


def _linear(row):
    j = row[18:30].reshape(6, 2)
    u = row[12:18]
    try:
        delta, _, rank, s = np.linalg.lstsq(j, u, rcond=1e-13)
    except np.linalg.LinAlgError as exc:
        raise ConvergenceError("unresolved_correction") from exc
    _check(rank == 2 and np.isfinite(delta).all(), "singular_correction")
    return delta, float(np.linalg.norm(u)), float(s[0] / s[1])


def solve(x, y, *, masses=UNIT, peak=1, max_time=2.0, radius=0.02):
    """Adjust the third vertex at a fixed sampled maximum of inertia.

    The first two vertices remain (−1/2,0), (1/2,0). max_time bounds
    time to the second rest in this frame. No period hint is required.
    """
    peak = _count(peak, 64)
    mass, horizon, trust = _options(masses, max_time, radius)
    start = _shape(x, y)
    p = start.copy()
    high = False
    unit = math.sqrt(sum(map(float, mass)) / 3)
    for iteration in range(24):
        rows, reason, _ = _flight(p, mass, peak, horizon, compensated=high)
        if len(rows) != peak and not high:
            high = True
            continue
        _check(len(rows) == peak, reason)
        row = rows[-1]
        delta, norm, condition = _linear(row)
        size = float(np.linalg.norm(delta))
        if not high and norm <= 1e-5 * unit and size <= 1e-6:
            high = True
            continue
        if high and norm < 1e-17 * unit and size < 1e-18:
            result = _record(p, mass, (2 * row[0], 2 * row[1]), peak)
            result["solve"] = dict(
                start=start[:2].tolist(),
                iterations=iteration,
                displacement=float(np.linalg.norm(p[:2] - start[:2])),
                correction=size,
                condition=condition,
            )
            return result
        if size > trust / 2:
            delta *= 0.5 * trust / size
        for reduction in range(8):
            q = _step(p, delta / 2**reduction)
            if not high:
                q[2:] = 0.0
            if q[1] <= 0 or np.linalg.norm(q[:2] - start[:2]) > trust:
                continue
            trial, _, _ = _flight(q, mass, peak, horizon, compensated=high)
            if (
                len(trial) == peak
                and np.linalg.norm(trial[-1, 12:18]) < (1 - 1e-4 / 2**reduction) * norm
            ):
                p = q
                break
        else:
            if not high and norm < 0.01 * unit:
                high = True
                continue
            raise ConvergenceError("no_descent")
    raise ConvergenceError("iteration_limit")


def solve_triangle(positions, *, masses=UNIT, peak=1, max_time=2.0, radius=0.02):
    """Use a labelled physical frame, fixing the first two vertices.

    max_time and radius are physical here. Return the normalized record
    and the corrected release, second brake and period in the input frame.
    """
    if not isinstance(positions, (list, tuple, np.ndarray)) or np.shape(positions) != (3, 2):
        raise ValueError("Expected three labelled planar vertices")
    q = np.array([[_number(x) for x in row] for row in positions])
    mass, horizon, trust = _options(masses, max_time, radius)
    edge = q[1] - q[0]
    length = math.hypot(*edge)
    if not (math.isfinite(length) and length > 0):
        raise ValueError("The base edge must have positive finite length")
    time_scale = length * math.sqrt(length)
    if not (math.isfinite(time_scale) and time_scale > 0):
        raise ValueError("Rescale the input triangle to a representable time scale")
    base = edge / length
    normal = np.array([-base[1], base[0]])
    midpoint = q[0] + 0.5 * edge
    offset = (q[2] - midpoint) / length
    x, y = float(offset @ base), float(offset @ normal)
    if not math.isfinite(x + y) or abs(y) <= 1e-14 * max(1, abs(x)):
        raise ValueError("Collinear or numerically unresolved triangle")
    if y < 0:
        normal = -normal
    result = solve(
        x, abs(y), masses=mass, peak=peak, max_time=horizon / time_scale, radius=trust / length
    )
    release = result["release"]
    corrected = q.copy()
    corrected[2] = midpoint + length * (
        float(release["x"]) * base + float(release["y"]) * normal
    )
    opposite = midpoint + length * (np.array(result["opposite"]) @ np.stack([base, normal]))
    result["physical_frame"] = dict(
        q0=corrected.tolist(),
        q_stop=opposite.tolist(),
        T=float(release["T"]) * time_scale,
        base_length=length,
        reflected=y < 0,
    )
    return result


def _signature(result):
    s = result["release"]
    return tuple(map(float, (s["x"], s["y"], s["T"])))


def _near(a, b):
    """Compare labelled releases only. This is not physical orbit equivalence."""
    if a["peak"] != b["peak"] or a["half_word"] != b["half_word"]:
        return False
    x, y, t = _signature(a)
    u, v, w = _signature(b)
    return max(abs(x - u), abs(y - v), abs(t / w - 1)) < 1e-12


def scan(
    bounds, *, masses=UNIT, peaks=1, max_time=2.0, radius=0.02, cells=3, levels=1, budget=8
):
    """Rank fixed-index corrections in an adaptively sampled rectangle.

    Bounds are x_min, x_max, y_min, y_max in the unit-base coordinates.
    This function does not certify cells or count geometric orbit classes.
    """
    if not isinstance(bounds, (tuple, list, np.ndarray)) or np.shape(bounds) != (4,):
        raise ValueError("Expected x_min, x_max, y_min, y_max")
    x0, x1, y0, y1 = map(_number, bounds)
    if not (x0 < x1 and 0 < y0 < y1 and math.isfinite(x1 - x0)):
        raise ValueError("Invalid rectangle")
    _count(peaks, 64)
    _count(cells, 64)
    _count(levels, 8, 0)
    _count(budget, 512)
    m, h, r = _options(masses, max_time, radius)
    size = cells << levels
    if any((b - a) / size < max(math.ulp(a), math.ulp(b)) for a, b in ((x0, x1), (y0, y1))):
        raise ValueError("Grid spacing is too small")
    events, missed = {}, Counter()
    step = 1 << levels
    active = [(i * step, j * step) for i, j in product(range(cells), repeat=2)]
    history = []

    def coordinates(i, j):
        return (
            x0 + (x1 - x0) * (i / size) if i < size else x1,
            y0 + (y1 - y0) * (j / size) if j < size else y1,
        )

    def probe(site):
        if site in events:
            return
        events[site] = {}
        x, y = coordinates(*site)
        try:
            rows, why, _ = _flight(_shape(x, y), m, peaks, h)
        except ValueError as exc:
            missed[str(exc)] += 1
            return
        if why:
            missed[why] += 1
        for k, row in enumerate(rows, 1):
            try:
                delta, speed, _ = _linear(row)
            except (ConvergenceError, np.linalg.LinAlgError):
                missed["singular"] += 1
                continue
            norm = float(np.linalg.norm(delta))
            if not math.isfinite(norm + speed):
                missed["nonfinite"] += 1
                continue
            # Rank by the local shape change still needed and penalize
            # Newton predictions that leave the rectangle.
            a, b = x - delta[0], y - delta[1]
            outside = math.hypot(max(0.0, x0 - a, a - x1), max(0.0, y0 - b, b - y1))
            if math.isfinite(norm + outside):
                events[site][k] = (norm + outside, speed)

    for depth in range(levels + 1):
        ranks = []
        for i, j in active:
            best = math.inf
            for u, v in product((0, step), repeat=2):
                p = i + u, j + v
                probe(p)
                for score, _ in events[p].values():
                    best = min(best, score)
            ranks.append((best, i, j))
        history.append(dict(depth=depth, cells=len(active), sites=len(events)))
        if depth < levels:
            step //= 2
            active = [
                (i + u, j + v)
                for _, i, j in sorted(ranks)[: max(cells, budget)]
                for u, v in product((0, step), repeat=2)
            ]
    queue = sorted(
        (score, speed, k, i, j)
        for (i, j), pairs in events.items()
        for k, (score, speed) in pairs.items()
    )
    attempts = []
    entries = []
    for score, _, peak, i, j in queue[:budget]:
        x, y = coordinates(i, j)
        log = dict(point=[x, y], peak=peak, score=score)
        attempts.append(log)
        try:
            row = solve(x, y, masses=m, peak=peak, max_time=h, radius=r)
        except (ConvergenceError, np.linalg.LinAlgError) as exc:
            log.update(status="unresolved", reason=str(exc))
            continue
        a, b, _ = _signature(row)
        if not (x0 <= a <= x1 and y0 <= b <= y1):
            log.update(status="outside_rectangle")
            continue
        duplicate = next((k for k, z in enumerate(entries) if _near(z, row)), None)
        if duplicate is None:
            log.update(status="retained", index=len(entries))
            entries.append(row)
        else:
            log.update(status="repeat", index=duplicate)
    return dict(
        status="numerical" if entries else "inconclusive",
        bounds=[x0, x1, y0, y1],
        masses=m.tolist(),
        options=dict(
            peaks=peaks, max_time=h, radius=r, cells=cells, levels=levels, budget=budget
        ),
        passes=history,
        scan_issues=dict(missed),
        proposals=len(queue),
        attempts=attempts,
        retained=entries,
    )


def continue_masses(release, target, *, peak=1, steps=8, budget=64, radius=0.01):
    """Attempt a sequence of nearby numerical solutions along a mass segment.

    Monitor the sampled half word and limit per-stage motion. No mathematical
    continuation or uniqueness claim is made between accepted samples.
    """
    _count(steps, 256)
    _count(budget, 1024)
    trust = _number(radius)
    if trust <= 0:
        raise ValueError("Expected a positive correction radius")
    goal = _masses(target)
    start = recheck(release, peak=peak)
    base = np.array(start["release"]["masses"])
    log = []
    path = [dict(fraction=0.0, result=start)]
    fraction, step = 0.0, 1.0 / steps
    for _ in range(budget):
        dest = min(1.0, fraction + step)
        if 1 - dest <= 32 * math.ulp(1.0):
            dest = 1.0
        if dest <= fraction or step < 1e-9:
            break
        m = goal if dest == 1.0 else (1.0 - dest) * base + dest * goal
        x, y, t = _signature(path[-1]["result"])
        guess = np.array([x, y])
        if len(path) > 1:
            previous = path[-2]
            diff = guess - np.array(_signature(previous["result"])[:2])
            predicted = diff * (dest - fraction) / (fraction - previous["fraction"])
            if np.linalg.norm(predicted) < trust and y + predicted[1] > 0:
                guess += predicted
        try:
            row = solve(*guess, masses=m, peak=peak, max_time=0.6 * t, radius=trust)
            a, b, new_time = _signature(row)
            _check(math.hypot(x - a, y - b) <= trust, "large_jump")
            _check(abs(new_time / t - 1) < 0.1, "period_jump")
            _check(row["half_word"] == start["half_word"], "crossing_change")
        except (ValueError, np.linalg.LinAlgError) as exc:
            log.append(dict(fraction=dest, status="unresolved", reason=str(exc)))
            step *= 0.5
            continue
        path.append(dict(fraction=dest, result=row))
        log.append(dict(fraction=dest, status="retained"))
        fraction = dest
        if fraction == 1.0:
            break
        step = min(1.0 / steps, step * 1.5)
    return dict(
        status="numerical" if fraction == 1.0 else "inconclusive",
        target=goal.tolist(),
        reached=fraction,
        attempts=log,
        path=path,
    )


def _unique(items):
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError(f"Duplicate input field {key!r}")
        result[key] = value
    return result


def _parser():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    sub = p.add_subparsers(dest="command", required=True)
    for mode, help_text in (
        ("solve", "Adjust one release without a period guess."),
        ("scan", "Rank and correct nearby releases on an adaptive grid."),
        ("check", "Retest a fixed normalized start and full period."),
        ("cartesian", "Independent numerical DOP853 diagnostic of a supplied full return."),
        ("continue", "Track numerical solutions as masses change."),
    ):
        c = sub.add_parser(mode, help=help_text, allow_abbrev=False)
        c.add_argument(
            "-o", "--output", type=Path, help="New JSON file. Defaults to standard output."
        )
        if mode not in ("scan", "cartesian"):
            c.add_argument(
                "--peak", type=int, default=1, help="Index of the sampled inertia maximum."
            )
        if mode not in ("check", "cartesian"):
            c.add_argument("--radius", type=float, default=0.01 if mode == "continue" else 0.02)
        if mode in ("solve", "scan"):
            c.add_argument(
                "--masses", type=float, nargs=3, default=UNIT, metavar=("M1", "M2", "M3")
            )
            c.add_argument(
                "--max-time",
                type=float,
                default=2.0,
                help="Maximum time to the opposite brake.",
            )
        else:
            c.add_argument(
                "input", type=Path, help="JSON file with x, y, T and optional masses and G."
            )
        if mode == "solve":
            g = c.add_mutually_exclusive_group(required=True)
            g.add_argument("--point", type=float, nargs=2, metavar=("X", "Y"))
            g.add_argument(
                "--vertices", type=float, nargs=6, metavar=("X1", "Y1", "X2", "Y2", "X3", "Y3")
            )
            c.add_argument(
                "--release-only",
                action="store_true",
                help="Output only the normalized release and period.",
            )
        elif mode == "scan":
            c.add_argument(
                "--bounds", type=float, nargs=4, required=True, metavar=("X0", "X1", "Y0", "Y1")
            )
            c.add_argument("--cells", type=int, default=3)
            c.add_argument("--levels", type=int, default=1)
            c.add_argument("--peaks", type=int, default=1)
            c.add_argument("--budget", type=int, default=8)
        elif mode == "continue":
            c.add_argument(
                "--target", type=float, nargs=3, required=True, metavar=("M1", "M2", "M3")
            )
            c.add_argument("--steps", type=int, default=8)
            c.add_argument("--budget", type=int, default=64)
    return p


def _run(args):
    if args.command == "solve":
        kw = dict(
            masses=args.masses, max_time=args.max_time, radius=args.radius, peak=args.peak
        )
        if args.point is not None:
            data = solve(*args.point, **kw)
        else:
            data = solve_triangle(np.asarray(args.vertices).reshape(3, 2), **kw)
        return data["release"] if args.release_only else data
    if args.command == "scan":
        return scan(
            args.bounds,
            peaks=args.peaks,
            masses=args.masses,
            max_time=args.max_time,
            radius=args.radius,
            cells=args.cells,
            levels=args.levels,
            budget=args.budget,
        )
    release = json.loads(
        args.input.read_bytes(), object_pairs_hook=_unique, parse_float=Decimal
    )
    if args.command == "cartesian":
        return cartesian(release)
    if args.command == "check":
        return recheck(release, peak=args.peak)
    return continue_masses(
        release,
        args.target,
        peak=args.peak,
        steps=args.steps,
        budget=args.budget,
        radius=args.radius,
    )


def main(argv=None):
    parser = _parser()
    args = parser.parse_args(argv)
    try:
        if args.output and args.output.exists():
            raise ValueError("Output already exists")
        try:
            data = _run(args)
        except ConvergenceError as exc:
            data = dict(status="inconclusive", reason=str(exc))
        text = json.dumps(data, indent=2, allow_nan=False)
        if args.output:
            with args.output.open("x") as f:
                print(text, file=f)
        else:
            print(text)
        return int(data.get("status") == "inconclusive")
    except (OSError, BuildError, ValueError, np.linalg.LinAlgError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
