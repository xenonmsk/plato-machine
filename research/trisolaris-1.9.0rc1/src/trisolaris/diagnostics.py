"""Numerical checks by direct integration of the labelled Cartesian equations.

No shooting kernel or catalogue is consulted. All thresholds and residuals use
Kepler units in which E = -1. See docs/diagnostics.md for the exact scope.
"""

from __future__ import annotations

import math
from itertools import permutations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

_ZERO = [[0, 0], [0, 0], [0, 0]]
_SWAP = str.maketrans("12", "21")
_LIMITS = {
    "position_error": 3e-7,
    "velocity_error": 3e-7,
    "brake_speed": 1e-7,
    "dilation": 2e-6,
    "energy_error": 1e-8,
    "edge_error": 1e-9,
    "edge_velocity_error": 1e-9,
    "angular_momentum_error": 1e-8,
    "momentum_error": 1e-8,
    "centre_of_mass_error": 1e-8,
    "virial_error": 3e-7,
}


def _require(test, message):
    if not test:
        raise ValueError(message)


def _number(x):
    _require(isinstance(x, (float, int, str)) and not isinstance(x, bool), "invalid_number")
    try:
        value = float(x)
    except (ValueError, OverflowError) as exc:
        raise ValueError("invalid_number") from exc
    _require(math.isfinite(value), "nonfinite_number")
    return value


def _vectors(x):
    _require(isinstance(x, list) and len(x) == 3, "expected_three_vectors")
    for row in x:
        _require(isinstance(row, list) and len(row) == 2, "expected_planar_vector")
    return np.array([complex(_number(a), _number(b)) for a, b in x])


def _distances(q):
    return abs(q - np.roll(q, 1, axis=-1))


def _shape(q):
    sides = np.sort(_distances(q))
    _require(sides[0] > 0, "collision")
    return (sides[:2] / sides[2]).tolist()


_COMMON = {"id", "G", "masses", "energy", "T", "T_free", "Ts", "T_star"}
_BRAKES = {"q_stop", "velocities_at_both"}
_CATALOGUE = {"row", "phase", "symmetry", "body_order", "reflect_y"} | {
    f"{name}_{suffix}"
    for name in ("x", "y", "T_free", "T_star")
    for suffix in ("places", "significant")
}
_FIELDS = {
    "release": {"x", "y"} | _BRAKES | _CATALOGUE,
    "state": {"q0", "v0"} | _BRAKES,
    "euler": {"vx", "vy"},
    "samples": {"samples"} | _BRAKES,
    "arcs": {
        "arcs",
        "q0",
        "m",
        "k",
        "ell",
        "sign",
        "status",
        "syzygy",
        "seed",
        "diagnostics",
        "normalization",
    }
    | _BRAKES,
}


def _schema(d):
    if "arcs" in d:
        kind = "arcs"
    elif "samples" in d:
        kind = "samples"
    elif "q0" in d or "v0" in d:
        kind = "state"
    elif "vx" in d or "vy" in d:
        kind = "euler"
    else:
        kind = "release"
    unknown = set(d) - _COMMON - _FIELDS[kind]
    if unknown:
        raise ValueError("unexpected_field_" + min(map(str, unknown)))
    if "id" in d:
        _require(type(d["id"]) in (str, int) and str(d["id"]).strip(), "invalid_id")
    if "status" in d:
        _require(d["status"] == "numerical", "expected_numerical_record")
    return kind


def _initial(d):
    """Read a unique input representation without inferring a missing velocity label."""
    _require(isinstance(d, dict), "expected_record")
    _require(_number(d.get("G", 1)) == 1, "unsupported_gravitational_constant")
    masses = d.get("masses", [1, 1, 1])
    _require(
        isinstance(masses, list) and list(map(_number, masses)) == [1] * 3, "unsupported_masses"
    )
    kind = _schema(d)
    if kind == "release":
        mode = "brake"
        q = np.array([-0.5, 0.5, complex(_number(d["x"]), _number(d["y"]))])
        v = np.zeros(3, complex)
    elif kind in ("state", "arcs"):
        q, v = _vectors(d["q0"]), _vectors(d.get("v0", _ZERO))
        mode = "state" if v.any() else "brake"
    elif kind == "euler":
        mode = "euler"
        w = complex(_number(d["vx"]), _number(d["vy"]))
        q, v = np.array([-1, 1, 0], complex), np.array([w, w, -2 * w])
    else:
        mode = "samples"
        rows = d["samples"]
        _require(isinstance(rows, list) and 2 <= len(rows) <= 40000, "invalid_sample_count")
        _require(
            all(isinstance(row, dict) and set(row) == {"t", "q", "v"} for row in rows),
            "expected_t_q_v_per_sample",
        )
        q, v = _vectors(rows[0]["q"]), _vectors(rows[0]["v"])
    if "arcs" in d:
        _require(
            {"q_stop", "energy"} <= d.keys(),
            "expected_arc_brakes_and_energy",
        )
        mode = "arcs"
    if "velocities_at_both" in d:
        _require(not v.any() and not _vectors(d["velocities_at_both"]).any(), "nonzero_brake")
    _require("q_stop" not in d or not v.any(), "unexpected_brake")
    period = _number(d["T"] if "T" in d else d["T_free"])
    _require(period > 0, "invalid_period")
    if "T_free" in d:
        _require(period == _number(d["T_free"]), "conflicting_periods")
    return mode, q, v, period


def _rhs(_, state):
    a, b, c, u, v, w, _ = state.tolist()
    ab, ac, bc = b - a, c - a, c - b
    _require(min(abs(ab), abs(ac), abs(bc)) > 1e-9, "near_collision")
    ab /= abs(ab) ** 3
    ac /= abs(ac) ** 3
    bc /= abs(bc) ** 3
    kinetic = 0.5 * (abs(u) ** 2 + abs(v) ** 2 + abs(w) ** 2)
    return u, v, w, ab + ac, bc - ab, -ac - bc, kinetic


def _relative_rhs(_, state):
    # Alongside the three labelled positions, evolve the three separations
    # as coordinates of their own to avoid subtracting nearly equal positions.
    _, _, _, u, v, w, _, ab, bc, ca, du, dv, dw = state.tolist()
    _require(min(abs(ab), abs(bc), abs(ca)) > 1e-9, "near_collision")
    ab /= abs(ab) ** 3
    bc /= abs(bc) ** 3
    ca /= abs(ca) ** 3
    a, b, c = ab - ca, bc - ab, ca - bc
    kinetic = 0.5 * (abs(u) ** 2 + abs(v) ** 2 + abs(w) ** 2)
    return u, v, w, a, b, c, kinetic, du, dv, dw, b - a, c - b, a - c


def _crossings(sol):
    """Interior signed-area changes, with the middle body at each interpolated zero."""
    a, b, c = sol.y[:3]
    area = ((b - a).conj() * (c - a)).imag

    def signed(t):
        x, y, z = sol.sol(t)[:3]
        return ((y - x).conjugate() * (z - x)).imag

    for j in np.flatnonzero(np.diff(np.signbit(area))):
        lo, hi = sol.t[j : j + 2]
        if signed(lo) * signed(hi) > 0:
            continue
        time = brentq(signed, lo, hi, xtol=1e-15)
        if 1e-12 < time < sol.t[-1] - 1e-12:
            q = sol.sol(time)[:3]
            # Side opposite label i is the difference of its two neighbours.
            middle = int(np.argmax(abs(np.roll(q, 1) - np.roll(q, -1))))
            yield time, str(1 + middle)


class _Check:
    """Collect scale-independent diagnostics over a set of independent flights."""

    def __init__(self, d):
        self.mode, q, v, self.period = _initial(d)
        self.origin = q.mean()
        q = q - self.origin
        sides = _distances(q)
        _require(sides.min() > 0, "collision_at_start")
        self.energy = float(np.vdot(v, v).real / 2 - (1 / sides).sum())
        _require(math.isfinite(self.energy) and self.energy < 0, "expected_negative_energy")
        if "energy" in d:
            specified = _number(d["energy"])
            _require(abs(specified / self.energy - 1) <= 1e-8, "energy_mismatch")
            self.energy = specified
        self.scale = -self.energy
        self.time_scale = self.scale**1.5
        self.period_star = self.period * self.time_scale
        _require(1e-4 <= self.period_star < math.inf, "invalid_scaled_period")
        for key in ("Ts", "T_star"):
            if key in d:
                _require(
                    abs(_number(d[key]) / self.period_star - 1) <= 1e-8,
                    "scaled_period_mismatch",
                )
        self.q, self.v = q * self.scale, v / math.sqrt(self.scale)
        _require(abs(self.v.mean()) * max(1, self.period_star) <= 1e-8, "centre_of_mass_drift")
        self.angular = np.vdot(self.q, self.v).imag
        self.expected = self.position(d["q_stop"]) if "q_stop" in d else None
        self.evaluations = 0
        self.duration = self.kinetic = 0.0
        self.minimum = math.inf
        self.metrics = {}
        self.reasons = []
        self.repeats = []
        self.extra = {}
        self.invariants(self.q, self.v)
        if self.expected is not None:
            self.invariants(self.expected, np.zeros(3, complex))

    def position(self, q):
        return (_vectors(q) - self.origin) * self.scale

    def measure(self, name, value):
        error = float(np.max(abs(value)))
        _require(math.isfinite(error), "nonfinite_diagnostic")
        self.metrics[name] = max(self.metrics.get(name, 0.0), error)

    def match(self, q, v, target_q, target_v):
        self.measure("position_error", q - target_q)
        self.measure("velocity_error", v - target_v)

    def brakes(self, start, stop):
        if self.expected is not None:
            self.measure("position_error", stop - self.expected)
        self.extra["shapes"] = [_shape(start), _shape(stop)]

    def invariants(self, q, v, edges=None):
        """Include submitted states as well as the integrator's accepted steps."""
        distances = _distances(q)
        if edges is not None:
            self.measure("edge_error", np.roll(q, -1, axis=-1) - q - edges)
            distances = abs(edges)
        _require(distances.min() > 0, "collision")
        self.minimum = min(self.minimum, float(distances.min()))
        kinetic = np.sum(abs(v) ** 2, axis=-1) / 2
        self.measure("energy_error", kinetic - (1 / distances).sum(axis=-1) + 1)
        angular = (q.conj() * v).imag.sum(axis=-1)
        self.measure("angular_momentum_error", angular - self.angular)
        self.measure("momentum_error", v.sum(axis=-1))
        self.measure("centre_of_mass_error", q.mean(axis=-1))

    def flight(self, q, v, duration):
        _require(0 < duration < math.inf, "invalid_duration")
        budget = self.evaluations + 500000

        relative = self.mode in ("arcs", "samples")
        initial = np.r_[q, v, 0j]
        if relative:
            initial = np.r_[initial, np.roll(q, -1) - q, np.roll(v, -1) - v]

        def rhs(t, state):
            self.evaluations += 1
            _require(self.evaluations <= budget, "integration_budget")
            return _relative_rhs(t, state) if relative else _rhs(t, state)

        sol = solve_ivp(
            rhs,
            (0, duration),
            initial,
            method="DOP853",
            rtol=2.5e-14,
            atol=3e-16,
            dense_output=True,
        )
        _require(sol.success and np.isfinite(sol.y).all(), "integration_failed")
        self.invariants(sol.y[:3].T, sol.y[3:6].T, sol.y[7:10].T if relative else None)
        if relative:
            self.measure(
                "edge_velocity_error",
                np.roll(sol.y[3:6], -1, axis=0) - sol.y[3:6] - sol.y[10:13],
            )
            self.extra["integration"] = "cartesian_with_relative_coordinates"
        self.duration += duration
        self.kinetic += float(sol.y[6, -1].real)
        return sol

    def probes(self, sol, *, span, offset=0.0, reverse=False, moving=False):
        # A shorter brake period forces an earlier simultaneous stop.
        for n in range(2, 17):
            local = span / n - offset
            if 0 <= local <= sol.t[-1]:
                point = sol.sol(sol.t[-1] - local if reverse else local)
                gap = max(abs(point[3:6]))
                if moving:
                    gap = max(abs(point[:6] - np.r_[self.q, self.v]))
                if gap <= 1e-7:
                    self.repeats.append(n)

    def report(self):
        # The Lagrange-Jacobi identity gives mean kinetic energy 1 between
        # matching states or zero-dilatation endpoints. This rejects tiny T.
        self.measure("virial_error", self.kinetic / self.duration - 1)
        if self.minimum < 1e-7:
            self.reasons.append("small_clearance")
        self.reasons += [k for k, v in self.metrics.items() if v > _LIMITS[k]]
        return dict(
            mode=self.mode,
            passed=not self.reasons,
            reasons=self.reasons,
            warnings=["possible_repetition"] if self.repeats else [],
            possible_subperiods=sorted(set(self.repeats)),
            status="numerical",
            energy=self.energy,
            T_star=self.period_star,
            evaluations=self.evaluations,
            sampled_clearance=self.minimum / self.scale,
            scaled_clearance=self.minimum,
            **self.metrics,
            **self.extra,
        )


def _direct(check):
    period = check.period_star
    if check.mode == "euler":
        # The involution q -> -P12 q fixes this initial state after time
        # reversal. A brake at T/4 therefore closes the orbit at T.
        quarter = check.flight(check.q, check.v, period / 4)
        q = quarter.y[:3, -1]
        v = quarter.y[3:6, -1]
        if max(abs(v)) <= _LIMITS["brake_speed"]:
            check.measure("brake_speed", v)
            check.brakes(q, -q[[1, 0, 2]])
            check.probes(quarter, span=period / 4)
            check.extra["closure"] = "quarter_brake"
            return quarter
        # Some Euler starts close without a brake. Integrate a full return.
        check.duration = check.kinetic = 0.0
    moving = bool(check.v.any())
    span = period if moving else period / 2
    sol = check.flight(check.q, check.v, span)
    if moving:
        check.match(sol.y[:3, -1], sol.y[3:6, -1], check.q, check.v)
        check.extra["closure"] = "labelled_return"
    else:
        check.measure("brake_speed", sol.y[3:6, -1])
        check.brakes(check.q, sol.y[:3, -1])
        check.extra["closure"] = "half_brake"
    check.probes(sol, span=span, moving=moving)
    return sol


def _samples(d, check):
    rows = d["samples"]
    times = np.array([_number(row["t"]) for row in rows])
    _require(times[0] == 0 and np.all(np.diff(times) > 0), "invalid_sample_times")
    fraction = times[-1] / check.period
    moving = bool(check.v.any())
    full = abs(fraction - 1) <= 1e-12
    _require(full or (not moving and abs(fraction - 0.5) <= 1e-12), "invalid_sample_span")
    times *= check.time_scale
    initial_q, initial_v = check.q, check.v
    span = check.period_star if moving else check.period_star / 2
    total = 0.0
    for i, row in enumerate(rows[1:]):
        start, end = times[i : i + 2]
        sol = check.flight(initial_q, initial_v, end - start)
        q, v = check.position(row["q"]), _vectors(row["v"]) / math.sqrt(check.scale)
        check.invariants(q, v)
        check.match(sol.y[:3, -1], sol.y[3:6, -1], q, v)
        total += float(max(abs(sol.y[:6, -1] - np.r_[q, v])))
        check.probes(sol, span=span, offset=start, moving=moving)
        if not moving and start <= span <= end:
            middle = sol.sol(span - start)
            check.measure("brake_speed", middle[3:6])
            check.brakes(check.q, middle[:3])
        initial_q, initial_v = q, v
    if full:
        check.match(initial_q, initial_v, check.q, check.v)
    else:
        check.measure("brake_speed", initial_v)
        check.measure("brake_speed", sol.y[3:6, -1])
        check.brakes(check.q, sol.y[:3, -1])
    if total > 1e-6:
        check.reasons.append("accumulated_sample_error")
    check.extra.update(
        closure="labelled_return" if full else "half_brake",
        accumulated_sample_error=total,
        flights=len(rows) - 1,
    )


def _launch(row, energy):
    """Recover the positive-root velocity chart in Cartesian coordinates."""
    a, b, u, v, left, right = row
    _require(a < -a - b < b and min(left, right) > 0, "invalid_euler_section")
    w = -(2 * a + b) * v / (a + 2 * b)
    potential = 1 / (b - a) - 1 / (2 * a + b) + 1 / (a + 2 * b)
    square = 4 * (energy + potential) - 3 * u * u - 4 * (v * v + v * w + w * w)
    _require(square > 0, "invalid_velocity_branch")
    x = (math.sqrt(square) - u) / 2
    p, r = complex(u, v), complex(x, w)
    q, v = np.array([a, b, -a - b], complex), np.array([p, r, -p - r])
    return [(q, v, left), (-q[[1, 0, 2]], v[[1, 0, 2]], right)]


def _arcs(d, check):
    raw = d["arcs"]
    _require(isinstance(raw, list) and 0 < len(raw) < 20000, "invalid_arc_count")
    _require("m" not in d or _number(d["m"]) == len(raw), "node_count_mismatch")
    rows = []
    for item in raw:
        _require(isinstance(item, list) and len(item) == 6, "invalid_arc")
        rows.append(list(map(_number, item)))
    half = math.fsum(t for row in rows for t in row[4:])
    _require(abs(2 * half / check.period - 1) <= 1e-10, "duration_mismatch")
    offset, word, rotation = 0.0, [], 1 + 0j
    previous_q, previous_v = check.q, check.v
    for j, row in enumerate(rows):
        for side, (q, v, duration) in enumerate(_launch(row, check.energy)):
            sol = check.flight(
                q * check.scale, v / math.sqrt(check.scale), duration * check.time_scale
            )
            check.probes(sol, span=check.period_star / 2, offset=offset, reverse=not side)
            offset += sol.t[-1]
            fragment = "".join(label for _, label in _crossings(sol))
            if not side:
                fragment = fragment[::-1] + "3"
            q, v = sol.y[:3, -1], sol.y[3:6, -1]
            check.measure("dilation", np.vdot(q, v).real)
            if (j + side) % 2:
                q, v = -q[[1, 0, 2]], -v[[1, 0, 2]]
                fragment = fragment.translate(_SWAP)
            word.append(fragment)
            if not side:
                if j == 0:
                    unit = np.vdot(q, check.q)
                    _require(abs(unit) > 0, "invalid_orientation")
                    rotation = unit / abs(unit)
                    check.to_first_node = rotation.conjugate()
                    first = q * rotation
                    check.measure("position_error", first - check.q)
                    check.measure("brake_speed", v)
                else:
                    # Transport the labelled joint to the release frame.
                    unit = (previous_q[1] - previous_q[0]) / (q[1] - q[0])
                    rotation = unit / abs(unit)
                    check.match(q * rotation, -v * rotation, previous_q, previous_v)
            else:
                previous_q, previous_v = q * rotation, v * rotation
    check.measure("brake_speed", previous_v)
    check.brakes(first, previous_q)
    half_word = "".join(word)
    full_word = half_word + half_word[::-1]
    if "syzygy" in d and full_word != d["syzygy"]:
        check.reasons.append("syzygy_mismatch")
    check.extra.update(closure="half_brake", flights=2 * len(rows), syzygy=full_word)


def _integrate(record):
    check = _Check(record)
    sol = None
    if check.mode == "arcs":
        _arcs(record, check)
    elif check.mode == "samples":
        _samples(record, check)
    else:
        sol = _direct(check)
    return check.report(), check, sol


def _diagnose(record):
    try:
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            return _integrate(record)
    except KeyError as exc:
        raise ValueError("missing_" + str(exc.args[0])) from exc
    except (TypeError, IndexError) as exc:
        raise ValueError("invalid_record_shape") from exc
    except ArithmeticError as exc:
        raise ValueError("unresolved_arithmetic") from exc


def verify_orbit(record: dict) -> dict:
    """Screen a planar unit-mass trajectory. A pass is only numerical evidence."""
    try:
        return _diagnose(record)[0]
    except ValueError as exc:
        return dict(status="numerical", passed=False, reasons=[str(exc)], warnings=[])


def _checked(record):
    report, check, sol = _diagnose(record)
    _require(report["passed"], ", ".join(report["reasons"]))
    _require(not report["possible_subperiods"], "possible_repetition")
    if check.mode == "samples" and not check.v.any():
        # Conversion needs continuous output over the whole first half-period.
        # Retain the measured opposite brake if it was supplied as a sample.
        rows = record["samples"]
        direct = dict(q0=rows[0]["q"], T=check.period)
        for row in rows:
            if abs(_number(row["t"]) / check.period - 0.5) < 1e-12:
                direct["q_stop"] = row["q"]
                break
        if "q_stop" in record:
            direct["q_stop"] = record["q_stop"]
        return _checked(direct)
    return check, sol


def _section(check, sol):
    """Pick the nearest transverse chart to T/4 and align its outer bodies."""
    crossings = sorted(_crossings(sol), key=lambda item: abs(item[0] - check.period_star / 4))
    for t, label in crossings:
        q, v = sol.sol(t)[:3], -sol.sol(t)[3:6]
        for i, j, k in permutations(range(3)):
            if k + 1 != int(label):
                continue
            edge = q[j] - q[i]
            radius = abs(edge) / 2
            rotation = edge.conjugate() / abs(edge)
            order = [i, j, k]
            points = q[order] * rotation / radius
            speeds = v[order] * rotation * math.sqrt(radius)
            a, b, c = points.real
            u, x, w = speeds
            transverse = (b - a) * (w - u).imag - (c - a) * (x - u).imag
            if a < c < b and (2 * x + u).real > 1e-6 and abs(transverse) > 1e-7:
                return t, radius, order, rotation, points, speeds
    raise ValueError("no_usable_euler_section")


def _pack(q):
    return [[repr(float(z.real)), repr(float(z.imag))] for z in q]


def _euler_velocity(record):
    velocity = complex(_number(record["vx"]), _number(record["vy"]))
    _require(velocity.real != 0 and velocity.imag != 0, "degenerate_euler_velocity")
    return velocity if velocity.real > 0 else -velocity


def euler_seed(record: dict) -> dict:
    """Convert a symmetric free fall to the Euler seed convention, if resolved."""
    check, sol = _checked(record)
    if check.mode == "euler" and check.extra["closure"] == "quarter_brake":
        u, period = _euler_velocity(record), check.period
    else:
        _require(check.mode == "brake", "expected_symmetric_brake_or_euler")
        t, radius, _, _, points, speeds = _section(check, sol)
        _require(
            abs(t - check.period_star / 4) < 1e-7
            and abs(points[2]) < 1e-7
            and abs(speeds[0] - speeds[1]) < 1e-7,
            "no_half_twist_symmetry",
        )
        u = (speeds[0] + speeds[1]) / 2
        period = check.period_star / radius**1.5
    seed = dict(vx=float(u.real), vy=float(abs(u.imag)), T=float(period))
    if type(record.get("id")) in (int, str) and str(record["id"]).strip():
        seed["id"] = record["id"]
    if check.mode == "brake":
        converted, _ = _checked(seed)
        _require(converted.extra["closure"] == "quarter_brake", "unresolved_euler_conversion")
    return seed


def _frame(check, order, rotation, phase, energy):
    return dict(
        origin_phase=phase,
        centre=[float(check.origin.real), float(check.origin.imag)],
        body_order=[i + 1 for i in order],
        rotation=[float(rotation.real), float(rotation.imag)],
        length_factor=float(check.energy / energy),
    )


def _prepared_arcs(record, check):
    """Keep submitted digits in the native chart and normalize external frames."""
    candidate = dict(
        status="numerical",
        syzygy=check.extra["syzygy"],
        m=len(record["arcs"]),
        masses=[1, 1, 1],
        velocities_at_both=[[0, 0] for _ in range(3)],
        arcs=record["arcs"],
        q0=record["q0"],
        q_stop=record["q_stop"],
        energy=record["energy"],
        T=record.get("T", record.get("T_free")),
        Ts=record.get("Ts", record.get("T_star", repr(check.period_star))),
    )
    if "id" in record:
        candidate["id"] = record["id"]
    rotation = check.to_first_node
    radius = max(abs(check.q).max(), abs(check.expected).max()) / check.scale
    if abs(check.origin) + abs(rotation - 1) * radius > 1e-9:
        candidate["q0"] = _pack(check.q * rotation / check.scale)
        candidate["q_stop"] = _pack(check.expected * rotation / check.scale)
        candidate["normalization"] = _frame(check, [0, 1, 2], rotation, 0, check.energy)
    return candidate


def prepare_candidate(record: dict) -> dict:
    """Construct a screened shooting record for the optional interval verifier."""
    check, sol = _checked(record)
    if check.mode == "arcs":
        return _prepared_arcs(record, check)
    if check.mode == "euler":
        _require(check.extra["closure"] == "quarter_brake", "expected_quarter_brake")
        u = _euler_velocity(record)
        period, energy = check.period, check.energy
        q0 = sol.y[:3, -1] / check.scale
        order, rotation, phase = [0, 1, 2], 1 + 0j, 0.25
        if _number(record["vx"]) < 0:
            order, rotation = [1, 0, 2], -1 + 0j
            q0 = -q0[order]
        stop = -q0[[1, 0, 2]]
        row = [-1, 1, u.real, u.imag, period / 4, period / 4]
    else:
        _require(check.mode == "brake", "expected_brake_or_euler")
        t, radius, order, rotation, points, speeds = _section(check, sol)
        energy, period = -radius, check.period_star / radius**1.5
        q0 = check.q[order] * rotation / radius
        phase = 0.0
        endpoint = check.expected if check.expected is not None else sol.y[:3, -1]
        stop = endpoint[order] * rotation / radius
        a, b, _ = points.real
        left = t / radius**1.5
        row = [a, b, speeds[0].real, speeds[0].imag, left, period / 2 - left]
    candidate = dict(
        status="numerical",
        m=1,
        masses=[1, 1, 1],
        q0=_pack(q0),
        q_stop=_pack(stop),
        velocities_at_both=[[0, 0] for _ in range(3)],
        energy=repr(float(energy)),
        T=repr(float(period)),
        Ts=repr(float(check.period_star)),
        arcs=[list(map(float, row))],
        normalization=_frame(check, order, rotation, phase, energy),
    )
    if type(record.get("id")) in (int, str):
        candidate["id"] = record["id"]
    screened, _ = _checked(candidate)
    candidate["syzygy"] = screened.extra["syzygy"]
    return candidate
