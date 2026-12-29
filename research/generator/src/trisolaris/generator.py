"""Multiple shooting for a family of equal-mass planar brake orbits."""

from __future__ import annotations

import math
from collections.abc import Iterator

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from ._native import ConvergenceError, flow
from ._predictor import BASE, BETA, ENERGY, MAX_RADIUS, THETA, Continuation, radius

# The independent input format accepts fewer than 20,000 Euler nodes.
MAX_NODES = 19_999


def _positive(name: str, value: int, upper: int) -> None:
    if type(value) is not int or not 1 <= value <= upper:
        raise ValueError(f"{name} must be an integer between 1 and {upper}.")


def _system(y: np.ndarray):
    """Assemble 2 brake conditions, 4(m-1) matching conditions and 2 brakes."""
    m = len(y)
    charts = y[:, :, :4]
    residual = np.concatenate(
        [
            charts[0, 0, 2:],
            (charts[:-1, 1] + charts[1:, 0] * [-1, -1, 1, 1]).ravel(),
            charts[-1, 1, 2:],
        ]
    )

    # Each node contributes two consecutive 4x4 blocks. Remove the two
    # unconstrained position rows at either end before forming the matrix.
    blocks = y[:, :, 4:20].reshape(m, 2, 4, 4).copy()
    blocks[:, 0, :2] *= -1
    node, side, i, j = np.indices(blocks.shape)
    boundary = node + side
    keep = (i >= 2) | ((boundary != 0) & (boundary != m))
    row = 4 * boundary + i - np.where(boundary == m, 4, 2)
    col = 4 * node + j
    matrix = coo_matrix((blocks[keep], (row[keep], col[keep])), shape=(4 * m, 4 * m))
    return residual, matrix.tocsc()


def _refine(nodes: np.ndarray, workers: int):
    for iteration in range(1, 16):
        y = flow(nodes, ENERGY, workers)
        residual, matrix = _system(y)
        try:
            shift = splu(matrix).solve(residual).reshape(-1, 4)
        except RuntimeError as exc:
            raise ConvergenceError("Singular shooting Jacobian.") from exc
        step = float(np.max(abs(shift)))
        error = float(np.max(abs(residual)))
        if not math.isfinite(step) or step > 0.15:
            raise ConvergenceError("Newton correction left the local branch.")
        if step < 3e-9 and error < 1e-10:
            if np.max(abs(nodes - BASE)) < 0.01:
                raise ConvergenceError("Converged to the seed.")
            return nodes, y, iteration, error, step
        nodes = nodes - shift
    raise ConvergenceError("Newton iteration limit reached.")


def _stitch(y: np.ndarray):
    """Check the physical joints and transport both brake triangles to a common frame."""
    z = y[:, :, 24:32:2] + 1j * y[:, :, 25:32:2]
    q1, q2, p1, p2 = np.moveaxis(z, -1, 0)
    q = np.stack((q1, q2, -q1 - q2), axis=2)
    p = np.stack((p1, p2, -p1 - p2), axis=2)
    e = q2 - q1
    rotation = e[:-1, 1] / e[1:, 0]
    rotation /= abs(rotation)
    position_gap = np.max(abs(q[:-1, 1] - q[1:, 0] * rotation[:, None]))
    velocity_gap = np.max(abs(p[:-1, 1] + p[1:, 0] * rotation[:, None]))
    stop_speed = np.max(abs(p[[0, -1], [0, 1]]))
    inner_speed = np.min(np.linalg.norm(p.reshape(-1, 3)[1:-1], axis=1))
    if not (max(position_gap, velocity_gap, stop_speed) < 1e-7 and inner_speed > 1e-8):
        raise ConvergenceError("Physical joint or brake check failed.")
    q_stop = q[-1, 1] * np.prod(rotation)
    if len(y) % 2:
        q_stop = -q_stop[[1, 0, 2]]
    diagnostics = dict(
        max_position_gap=float(position_gap),
        max_velocity_gap=float(velocity_gap),
        max_brake_speed=float(stop_speed),
        min_interior_section_speed=float(inner_speed),
        sampled_clearance=float(y[:, :, 21].min()),
    )
    return q[0, 0], q_stop, diagnostics


def _word(y: np.ndarray) -> str:
    exchange = str.maketrans("12", "21")
    fragments = []
    for j, (a, b) in enumerate(y[:, :, 22].astype(int)):
        if any(len(str(v)) != 2 or set(str(v)) - set("123") for v in (a, b)):
            raise ConvergenceError("Unexpected collinearity count for this branch.")
        text = str(a)[::-1] + "3" + str(b).translate(exchange)
        fragments.append(text.translate(exchange) if j % 2 else text)
    half = "".join(fragments)
    return half + half[::-1]


def _pack(q: np.ndarray) -> list[list[str]]:
    return [[repr(float(z.real)), repr(float(z.imag))] for z in q]


def _solve(m: int, ell: int, bank: Continuation, workers: int) -> dict:
    guess = bank.predict(m, ell)
    nodes, y, iterations, error, step = _refine(guess, workers)
    q0, q_stop, metrics = _stitch(y)
    word = _word(y)
    period = 2 * math.fsum(y[:, :, 20].ravel())
    bank.add(nodes, ell)
    return {
        "id": f"{m}_{ell}_1",
        "status": "numerical",
        "m": m,
        "ell": ell,
        "k": ell / 2,
        "masses": [1, 1, 1],
        "energy": repr(ENERGY),
        "q0": _pack(q0),
        "q_stop": _pack(q_stop),
        "velocities_at_both": [[0, 0], [0, 0], [0, 0]],
        "T": repr(period),
        "Ts": repr(period * (-ENERGY) ** 1.5),
        "arcs": np.column_stack((nodes, y[:, :, 20])).tolist(),
        "syzygy": word,
        "diagnostics": {
            "iterations": iterations,
            "shape_residual": error,
            "newton_step": step,
            **metrics,
        },
    }


def _solve_with_bootstrap(m: int, ell: int, bank: Continuation, workers: int) -> dict:
    """Start close to the seed and approach 5/9 via successive mediants."""
    target = radius(m, ell)
    if target > 0.06:
        for j in range(6):
            a, b = 34 + 9 * j, 19 + 5 * j
            if radius(a, b) >= target:
                break
            if not bank.contains(a, b):
                _solve(a, b, bank, workers)
    return _solve(m, ell, bank, workers)


def generate(m: int, ell: int, *, workers: int = 1, ordered: bool = False) -> dict:
    """Compute one numerical candidate. Raise ConvergenceError on failed shooting."""
    _positive("m", m, MAX_NODES)
    _positive("ell", ell, m)
    _positive("workers", workers, 64)
    if math.gcd(m, ell) != 1:
        raise ValueError("m and ell must be coprime.")
    if type(ordered) is not bool:
        raise ValueError("ordered must be a boolean.")
    if ordered:
        # The local predictor can need lower-denominator fits. Reconstruct
        # them from the seed, without loading a catalogue or saved nodes.
        radius(m, ell)
        for index, row in enumerate(search(m, limit=m * m, workers=workers)):
            if (row["m"], row["ell"]) == (m, ell):
                row["diagnostics"]["earlier_solutions"] = index
                return row
        raise ConvergenceError("Ordered continuation did not reach this phase pair.")
    return _solve_with_bootstrap(m, ell, Continuation(), workers)


def search(max_m: int, *, limit: int = 3, workers: int = 1) -> Iterator[dict]:
    """Yield up to limit successful candidates from an increasing scan of m."""
    _positive("max_m", max_m, MAX_NODES)
    _positive("limit", limit, MAX_NODES**2)
    _positive("workers", workers, 64)
    bank = Continuation()
    for m in range(3, max_m + 1):
        upper = math.floor(m * THETA / math.pi)
        lower = math.ceil(m * (THETA + BETA * MAX_RADIUS**2) / math.pi)
        for ell in range(upper, lower - 1, -1):
            if math.gcd(m, ell) != 1:
                continue
            try:
                candidate = _solve_with_bootstrap(m, ell, bank, workers)
            except ConvergenceError:
                continue
            yield candidate
            limit -= 1
            if not limit:
                return
