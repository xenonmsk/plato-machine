"""Cubic seed graph and continuation within a single numerical family."""

from __future__ import annotations

import math

import numpy as np

# Binary64 approximation to row 1 of the Hristov et al. (2025) Euler table.
BASE = np.array([-1.0, 1.0, 0.793282993639679, 0.3970703737707815])
ENERGY = float(3 * (BASE[2] ** 2 + BASE[3] ** 2) - 2.5)

# Numerical Taylor coefficients of the Euler-section graph. See docs/generator.md.
# Only one term per conjugate pair is stored.
THETA = 1.758754866151576
BETA = -0.9741288211663649
MAX_RADIUS = 0.118
Z = np.array(
    [
        0.7272616122537727 + 1.8097525687285192j,
        -1.6419871485691064 - 1.0526119971819274j,
        -0.6156955763077157 + 1.5633587307555379j,
        -0.335783246625135 + 0.7034957691545913j,
    ]
)
Z2 = np.array(
    [
        1.3945902764784286 - 4.406291349702625j,
        -0.32045500831082524 + 4.610595849275977j,
        -1.749991107459628 - 1.5256429003884096j,
        -0.9700450576536737 - 1.5716029927177777j,
    ]
)
ZZ_BAR = np.array(
    [
        5.788382821337899,
        -5.788382821337899,
        5.219469738637007,
        4.049919587415244,
    ]
)
Z3 = np.array(
    [
        -5.879016203832778 - 0.2855902937960602j,
        2.900755236904304 - 5.12152442114759j,
        2.4598400462270016 - 1.8303862542214062j,
        2.767888676845199 - 1.2760043286268468j,
    ]
)
Z2_Z_BAR = np.array(
    [
        2.0721051761167897 - 13.337249862575215j,
        12.464151704966444 + 2.0560118408785715j,
        -3.128941355272439 + 8.633753253200918j,
        -3.422160867629142 + 7.855095224314086j,
    ]
)


def radius(m: int, ell: int) -> float:
    """Amplitude estimate for an angular increment pi * ell / m."""
    square = (math.pi * ell / m - THETA) / BETA
    if not 0 < square <= MAX_RADIUS**2:
        raise ValueError(f"Outside this family's search window (0 < r <= {MAX_RADIUS}).")
    return math.sqrt(square)


def phases(m: int, ell: int) -> np.ndarray:
    # Reduce integer multiples before evaluating the trigonometric functions.
    return (math.pi / m) * (np.arange(m, dtype=np.int64) * ell % (2 * m))


def cubic(m: int, ell: int) -> np.ndarray:
    z = radius(m, ell) * np.exp(1j * phases(m, ell))[:, None]
    norm2 = (z * z.conjugate()).real
    positive_modes = z * Z + z**2 * Z2 + z**3 * Z3 + z * norm2 * Z2_Z_BAR
    return BASE + 2 * positive_modes.real + norm2 * ZZ_BAR


def harmonics(m: int, ell: int) -> np.ndarray:
    angle = phases(m, ell)[:, None] * np.arange(1, 13)
    return np.column_stack([np.ones(m), np.cos(angle), np.sin(angle)])


class Continuation:
    """Transfer a numerical correction between nearby phase increments."""

    def __init__(self):
        self._fits: dict[float, np.ndarray] = {}

    def contains(self, m: int, ell: int) -> bool:
        return radius(m, ell) in self._fits

    def add(self, nodes: np.ndarray, ell: int) -> None:
        m = len(nodes)
        if m < 25:
            return  # too few samples for 12 sine/cosine pairs and a constant
        r = radius(m, ell)
        fit = np.linalg.lstsq(harmonics(m, ell), nodes - cubic(m, ell), rcond=None)
        if fit[2] == 25:
            self._fits[r] = fit[0] / r**4

    def predict(self, m: int, ell: int) -> np.ndarray:
        r = radius(m, ell)
        guess = cubic(m, ell)
        nearby = [s for s in self._fits if 0.65 < r / s < 1.6]
        if not nearby:
            return guess
        nearby.sort(key=lambda s: abs(s - r))
        coeff = self._fits[nearby[0]]
        for count in (5, 7, 10, 14, 22):
            if count > len(nearby):
                break
            samples = nearby[:count]
            offsets = np.asarray(samples) - r
            power = np.vander(offsets / abs(offsets[-1]), 5, increasing=True)
            weights, _, rank, _ = np.linalg.lstsq(
                power.T, [1.0, 0.0, 0.0, 0.0, 0.0], rcond=None
            )
            if rank == 5 and np.linalg.norm(weights, 1) < 20:
                coeff = sum(w * self._fits[s] for w, s in zip(weights, samples))
                break
        return guess + r**4 * (harmonics(m, ell) @ coeff)
