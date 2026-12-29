"""Numerical saddle-centre screening and shooting from an Euler half-twist."""

from __future__ import annotations

import copy
import functools
import math
from dataclasses import dataclass, replace
from numbers import Real

import numpy as np
from scipy.linalg import eig, eigvals
from scipy.sparse.linalg import splu

from ._native import ConvergenceError, seed_flow
from ._predictor import harmonics, phases
from .generator import MAX_NODES, _pack, _positive, _stitch, _system

_REVERSAL = np.array([1.0, 1.0, -1.0, -1.0])


def _read(record: dict) -> tuple[float, float, float]:
    if not isinstance(record, dict) or not {"vx", "vy", "T"}.issubset(record):
        raise ValueError("An Euler seed needs vx, vy and T.")
    if set(record) - {"id", "vx", "vy", "T", "masses"}:
        raise ValueError(
            "Unexpected seed field. Supply only vx, vy, T and optional id, masses."
        )
    if "id" in record and (
        type(record["id"]) not in (str, int) or not str(record["id"]).strip()
    ):
        raise ValueError("The seed id must be a nonempty string or an integer.")
    masses = record.get("masses", [1, 1, 1])
    if not (
        isinstance(masses, list)
        and len(masses) == 3
        and all(type(m) in (int, float) and m == 1 for m in masses)
    ):
        raise ValueError("The Euler model requires three unit masses.")
    values = [record[key] for key in ("vx", "vy", "T")]
    if any(isinstance(value, bool) or not isinstance(value, (Real, str)) for value in values):
        raise ValueError("vx, vy and T must be finite numbers or decimal strings.")
    try:
        vx, vy, period = map(float, values)
    except (OverflowError, ValueError) as exc:
        raise ValueError("Invalid velocity or period.") from exc
    if not all(map(math.isfinite, (vx, vy, period))):
        raise ValueError("vx, vy and T must be finite.")
    if vx <= 0 or vy == 0 or period <= 0:
        raise ValueError("This section requires vx > 0, vy != 0 and T > 0.")
    if 3 * (vx * vx + vy * vy) >= 2.5:
        raise ValueError("A bound seed must have negative energy.")
    return vx, vy, period


@dataclass(frozen=True)
class _Seed:
    base: np.ndarray
    energy: float
    quarter: float
    workers: int
    compensated: bool = False

    def flights(self, x, samples_only=False):
        return seed_flow(
            x,
            self.energy,
            self.workers,
            self.quarter,
            compensated=self.compensated,
            samples_only=samples_only,
        )


@dataclass(frozen=True)
class _Predictor:
    seed: _Seed
    theta: float
    v: np.ndarray
    beta: float
    c0: np.ndarray
    c2: np.ndarray
    c1: np.ndarray
    c3: np.ndarray

    @property
    def limit(self):
        # Keep the higher harmonics small and the change of angle local.
        quadratic = float(np.max(abs(self.c0) + abs(self.c2)))
        cubic = float(np.max(abs(self.c1) + abs(self.c3)))
        return min(
            0.8,
            0.3 / max(quadratic, 1e-12),
            math.sqrt(0.15 / max(cubic, 1e-12)),
            math.sqrt(0.18 / abs(self.beta)),
        )

    def radius(self, m, ell):
        square = (math.pi * ell / m - self.theta) / self.beta
        if not 0 < square <= self.limit**2:
            raise ValueError("Requested phase is outside the estimated local search window.")
        return math.sqrt(square)

    def guess(self, m, ell, sign):
        r = self.radius(m, ell)
        z = sign * r * np.exp(1j * phases(m, ell))[:, None]
        return (
            self.seed.base
            + (z * self.v + z**3 * self.c3 + z**2 * self.c2 + r**2 * z * self.c1).real
            + r**2 * self.c0
        )


def _centre(charts, diagnostics):
    a, b = charts[:, 4:20].reshape(2, 4, 4)
    ra = _REVERSAL[:, None] * a
    values, vectors = eig(b, ra)
    condition = float(np.linalg.cond(a))
    if not (np.isfinite(values).all() and math.isfinite(condition)):
        raise ConvergenceError("Singular section pencil.")
    diagnostics.update(
        condition=condition,
        eigenvalues=[[float(z.real), float(z.imag)] for z in values],
    )
    if condition > 1e9:
        raise ConvergenceError("Ill-conditioned section derivative.")
    centre = np.flatnonzero((values.imag > 1e-4) & (abs(abs(values) - 1) < 1e-4))
    real = values[abs(values.imag) < 1e-8].real
    if len(centre) != 1 or len(real) != 2 or min(abs(real)) >= 0.999 or max(abs(real)) <= 1.001:
        raise ConvergenceError("No resolved saddle-centre spectrum.")
    diagnostics["reciprocity_error"] = float(abs(np.prod(real) - 1))
    if diagnostics["reciprocity_error"] > 0.01:
        raise ConvergenceError("Inconsistent reciprocal multipliers.")
    j = centre[0]
    theta = float(np.angle(values[j]))
    v = vectors[:, j]
    # In the brake phase A'v has real positions and imaginary velocities.
    g = (a @ v) * [1, 1, 1j, 1j]
    phase = np.exp(-1j * np.angle(g[np.argmax(abs(g))]))
    v = v * phase / np.linalg.norm(v)
    mismatch = float(np.linalg.norm((g * phase).imag) / np.linalg.norm(g))
    diagnostics.update(theta=theta, ratio=theta / math.pi, phase_error=mismatch)
    if not mismatch < 1e-4:
        raise ConvergenceError("Inconsistent brake phase of the central eigenvector.")
    return a, b, theta, v


def _harmonics(seed, charts, a, b, theta, v, h, word):
    """Sample a small circle twice to estimate the quadratic and cubic terms."""
    n = 12
    z = np.exp(2j * np.pi * np.arange(n) / n)[:, None]
    lam = np.exp(1j * theta)
    ra = _REVERSAL[:, None] * a

    def pencil(k):
        return b - lam**k * ra

    def nonlinear(x):
        # Remove affine terms before Fourier projection. Otherwise small errors in
        # the numerical eigenpair are amplified by 1/h² in the cubic estimate.
        y, labels = seed.flights(x, samples_only=True)
        if (labels != word).any():
            raise ConvergenceError("A Fourier sample changed the crossing sequence.")
        linear = np.stack([(x - seed.base) @ mat.T for mat in (a, b)], axis=1)
        return y[:, :, :4] - charts[:, :4] - linear

    def coefficient(samples, k):
        return z[:, 0] ** (-k) @ (samples[:, 1] - lam**k * samples[:, 0] * _REVERSAL) / n

    circle = seed.base + h * (z * v).real
    quadratic = nonlinear(circle)
    c0 = np.linalg.solve(pencil(0), -coefficient(quadratic, 0).real / h**2).real
    c2 = np.linalg.solve(pencil(2), -2 * coefficient(quadratic, 2) / h**2)
    cubic = nonlinear(circle + h**2 * (c0 + (z**2 * c2).real))
    first = 2 * coefficient(cubic, 1) / h**3
    left = np.linalg.svd(pencil(1))[0][:, -1]
    direction = 1j * lam * (ra @ v)
    beta = np.vdot(left, first) / np.vdot(left, direction)
    c1 = np.linalg.pinv(pencil(1), rcond=1e-7) @ (beta.real * direction - first)
    c3 = np.linalg.solve(pencil(3), -2 * coefficient(cubic, 3) / h**3)
    return beta, np.array([c0, c2, c1, c3])


def _estimate(seed, diagnostics, y, words):
    charts = y[0]
    velocity = charts[:, 28:].reshape(2, 2, 2)
    velocity = np.concatenate((velocity, -velocity.sum(axis=1, keepdims=True)), axis=1)
    brake = float(np.max(np.linalg.norm(velocity, axis=2)))
    error = float(np.max(abs(charts[:, 20] / seed.quarter - 1)))
    diagnostics.update(
        max_brake_speed=brake,
        relative_time_error=error,
        sampled_clearance=float(min(charts[:, 21])),
        quarter_syzygy=words[0, 0].decode("ascii"),
    )
    if brake > 1e-7 or error > 1e-8 or words[0, 0] != words[0, 1]:
        raise ConvergenceError("The quarter-period brake test failed.")
    a, b, theta, v = _centre(charts, diagnostics)
    # Large circles distort the cubic approximation. Small circles amplify
    # roundoff in the flights. Keep only a consistent pair on the same section.
    condition = diagnostics["condition"]
    h = 0.008 if condition < 1e5 else 0.002
    if seed.compensated and condition >= 1e5:
        h = 0.000125 if condition >= 1e8 else 0.0005

    previous = None
    failure = None
    for j in range(6 if seed.compensated else 2):
        step = math.ldexp(2 * h, -j)
        try:
            current = _harmonics(seed, charts, a, b, theta, v, step, words[0, 0])
        except ConvergenceError as exc:
            previous = None
            failure = exc
            continue
        if previous is not None:
            try:
                return _pair(seed, theta, v, previous, current, step, diagnostics)
            except ConvergenceError as exc:
                failure = exc
        previous = current
    raise ConvergenceError(str(failure) if failure else "No adjacent circle estimates.")


def _pair(seed, theta, v, coarse, fine, h, diagnostics):
    # Richardson extrapolation cancels the leading quadratic sampling bias.
    beta = (4 * fine[0] - coarse[0]) / 3
    graph = (4 * fine[1] - coarse[1]) / 3
    if not (np.isfinite(beta) and np.isfinite(graph).all() and abs(beta.real) >= 1e-8):
        raise ConvergenceError("Could not resolve the amplitude correction.")
    drift = float(abs(fine[0] - coarse[0]) / abs(beta.real))
    graph_drift = float(np.max(abs(fine[1] - coarse[1])) / max(1e-12, np.max(abs(graph))))
    diagnostics.update(
        sample_radii=[2 * h, h],
        beta=float(beta.real),
        beta_imaginary=float(beta.imag),
        beta_relative_change=drift,
        graph_relative_change=graph_drift,
        beta_samples=[[float(x.real), float(x.imag)] for x in (coarse[0], fine[0])],
    )
    if drift > 0.15 or abs(beta.imag) > 0.05 * abs(beta.real) or graph_drift > 0.15:
        raise ConvergenceError(
            "Inconsistent graph or amplitude correction at two sample radii."
        )
    predictor = _Predictor(seed, theta, v, float(beta.real), graph[0].real, *graph[1:])
    diagnostics.update(max_radius=predictor.limit)
    return predictor


def _retry_screen(flights, report):
    """Decide when another integration is worth its cost. Never accept a seed here."""
    if "reciprocity_error" in report:
        return True
    if report.get("max_brake_speed", math.inf) > 1e-6 or report["relative_time_error"] > 1e-6:
        return False
    if report.get("condition", 0) > 1e9:
        return False
    if "eigenvalues" in report:
        values = np.array([complex(*pair) for pair in report["eigenvalues"]])
    else:
        a, b = flights[0, :, 4:20].reshape(2, 4, 4)
        if np.linalg.cond(a) > 1e9:
            return False
        values = eigvals(b, _REVERSAL[:, None] * a)
    return np.count_nonzero(abs(values.imag) < 1e-8) == 2 and any(
        z.imag > 1e-4 and abs(abs(z) - 1) < 0.25 for z in values
    )


@functools.lru_cache(maxsize=128)
def _prepare(vx, vy, period, workers):
    energy = 3 * (vx * vx + vy * vy) - 2.5
    seed = _Seed(np.array([-1.0, 1.0, vx, vy]), energy, period / 4, workers)
    ts = period * (-energy) ** 1.5
    if not math.isfinite(ts) or ts <= 0:
        raise ValueError("Invalid scale-invariant period.")
    for compensated in (False, True):
        seed = replace(seed, compensated=compensated)
        diagnostics = dict(energy=energy, Ts=ts, compensated=compensated)
        flights = None
        try:
            with np.errstate(all="raise"):
                flights, words = seed.flights(seed.base[None, :])
                predictor = _estimate(seed, diagnostics, flights, words)
        except (ConvergenceError, np.linalg.LinAlgError, ArithmeticError) as exc:
            # A near-unit pair with an unreliable reciprocal, phase or graph
            # warrants recomputation from the initial conditions. Apply all
            # gates afresh, including the quarter-period and spectrum tests.
            if not compensated and flights is not None and _retry_screen(flights, diagnostics):
                continue
            return None, dict(diagnostics, eligible=False, reasons=[str(exc)])
        return predictor, dict(diagnostics, eligible=True, reasons=[])


def analyze_seed(record: dict, *, workers: int = 1) -> dict:
    """Screen one Euler half-twist as a numerical predictor for local shooting."""
    _positive("workers", workers, 64)
    try:
        seed = _read(record)
        _, diagnostics = _prepare(*seed, workers)
    except (ValueError, ArithmeticError) as exc:
        return {"eligible": False, "reasons": [str(exc)]}
    return dict(copy.deepcopy(diagnostics), id=record.get("id"), status="numerical")


def _refine(seed, nodes):
    previous_error = math.inf
    for iteration in range(1, 16):
        y, labels = seed.flights(nodes)
        residual, matrix = _system(y)
        try:
            shift = splu(matrix).solve(residual).reshape(-1, 4)
        except RuntimeError as exc:
            raise ConvergenceError("Singular shooting Jacobian.") from exc
        step = float(np.max(abs(shift)))
        error = float(np.max(abs(residual)))
        amplitude = float(np.max(abs(nodes - seed.base)))
        if amplitude < 1e-6:
            raise ConvergenceError("Converged to the seed.")
        if not step < min(0.15, amplitude * 2):
            raise ConvergenceError("Newton correction left the local branch.")
        if step < 1e-8 and error < 2e-9:
            q0, q_stop, metrics = _stitch(y)
            metrics.update(
                iterations=iteration,
                shape_residual=error,
                newton_step=step,
                compensated=seed.compensated,
            )
            return nodes, y, labels, q0, q_stop, metrics
        # A small residual can plateau after a close approach. Recompute with
        # compensated arithmetic before giving up on the local Newton solve.
        if not seed.compensated and previous_error < 1e-6 and error > 0.25 * previous_error:
            seed = replace(seed, compensated=True)
        previous_error = error
        nodes = nodes - shift
    raise ConvergenceError("Newton iteration limit reached.")


def _shoot(model, m, ell, sign):
    guess = model.guess(m, ell, sign)
    bridge = []
    try:
        solution = _refine(model.seed, guess)
    except ConvergenceError:
        # For larger detunings continue along neighbouring rational phases
        # k/n satisfying k*m - n*ell = ±1, on the side closer to the seed.
        if model.radius(m, ell) < 0.5 * model.limit:
            raise
        delta = -1 if model.beta > 0 else 1
        start = -delta * pow(ell, -1, m) % m
        threshold = math.pi / (m * abs(math.pi * ell / m - model.theta))
        start += m * math.ceil((max(25, 1.05 * threshold) - start) / m)
        if start + 5 * m > 256:
            raise
        fit = None
        for n in range(start, start + 6 * m, m):
            k = (ell * n + delta) // m
            bridge.append([n, k])
            base = model.guess(n, k, sign)
            basis = model.radius(n, k) ** 4 * harmonics(n, k)
            trial = base if fit is None else base + basis @ fit
            nodes = _refine(model.seed, trial)[0]
            fit, _, rank, _ = np.linalg.lstsq(basis, nodes - base, rcond=None)
            if rank < basis.shape[1]:
                raise ConvergenceError("Rank-deficient continuation fit.")
        correction = model.radius(m, ell) ** 4 * (harmonics(m, ell) @ fit)
        solution = _refine(model.seed, guess + correction)
    mismatch = np.linalg.norm(solution[0] - guess) / np.linalg.norm(guess - model.seed.base)
    if not mismatch < 0.5:
        raise ConvergenceError("Solution departed from the requested phase template.")
    solution[-1].update(relative_template_error=float(mismatch), continuation=bridge)
    return solution


def _word(labels):
    exchange = str.maketrans("12", "21")
    fragments = []
    for j, (a, b) in enumerate(labels):
        text = a.decode("ascii")[::-1] + "3" + b.decode("ascii").translate(exchange)
        fragments.append(text.translate(exchange) if j % 2 else text)
    half = "".join(fragments)
    return half + half[::-1]


def generate_from_seed(
    record: dict, m: int, ell: int, *, sign: int = 1, workers: int = 1
) -> dict:
    """Shoot a numerical candidate near a user-supplied Euler seed."""
    _positive("m", m, MAX_NODES)
    _positive("ell", ell, m)
    _positive("workers", workers, 64)
    if m < 3 or math.gcd(m, ell) != 1:
        raise ValueError("Need m >= 3 and coprime m and ell.")
    if type(sign) is not int or sign not in (-1, 1):
        raise ValueError("sign must be +1 or -1.")
    vx, vy, period = _read(record)
    model, analysis = _prepare(vx, vy, period, workers)
    if model is None:
        raise ConvergenceError(analysis["reasons"][0])
    nodes, y, labels, q0, q_stop, metrics = _shoot(model, m, ell, sign)
    if (labels != analysis["quarter_syzygy"].encode("ascii")).any():
        raise ConvergenceError("Solution changed the seed crossing sequence.")
    total = 2 * math.fsum(y[:, :, 20].ravel())
    energy = model.seed.energy
    return {
        "id": f"{record.get('id', 'seed')}_{m}_{ell}_{sign}",
        "status": "numerical",
        "m": m,
        "ell": ell,
        "k": ell / 2,
        "sign": sign,
        "seed": dict(vx=vx, vy=vy, T=period),
        "masses": [1, 1, 1],
        "energy": repr(energy),
        "q0": _pack(q0),
        "q_stop": _pack(q_stop),
        "velocities_at_both": [[0, 0], [0, 0], [0, 0]],
        "T": repr(total),
        "Ts": repr(total * (-energy) ** 1.5),
        "arcs": np.column_stack((nodes, y[:, :, 20])).tolist(),
        "syzygy": _word(labels),
        "diagnostics": dict(
            metrics, theta=model.theta, beta=model.beta, radius=model.radius(m, ell)
        ),
    }
