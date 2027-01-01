"""Estimate the local rotation coefficient of a symmetric Euler seed.

Numerical diagnostic only. The phase grids sample the same section solver.
AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2
"""

import argparse
import csv
import ctypes
import functools
import json
import math
from decimal import Decimal
from hashlib import sha256
from pathlib import Path

import numpy as np
from precision_check import CREDIT, read_input, require

from trisolaris._native import BuildError, _compile
from trisolaris.seeds import _REVERSAL, _centre, _read

SHIFTS = (0.25, 0.71)
N = 18
TOLERANCE = 1e-6


@functools.lru_cache(maxsize=2)
def _function(samples):
    library = _compile(
        "_centered.cpp", includes=("_flight.cpp",), compensated=True, samples_only=samples
    )
    fn = library.offsets if samples else library.center
    p, i, d = ctypes.c_void_p, ctypes.c_int, ctypes.c_double
    fn.argtypes = [d, d, d, p, p, i, p] + ([p, i] if samples else [])
    fn.restype = i
    return fn


def _checked(status, rows):
    require(status != 1, "Euler ordering or velocity branch lost")
    require(status == 0, "Could not locate the requested section")
    require(np.isfinite(rows).all() and np.all(rows[..., 21] > 0), "Invalid section data")


class _Section:
    """Keep both base charts and all derivatives local to this seed."""

    def __init__(self, vx, vy, period):
        require(period / 4 > 0 and math.isfinite(1.1 * (period / 4)), "Invalid quarter period")
        self.seed = (vx, vy, period / 4)
        self.base = np.empty((2, 32))
        self.affine = np.empty((2, 4, 5, 2))
        labels = np.zeros(2, dtype="S256")
        status = _function(False)(
            *self.seed,
            self.base.ctypes.data,
            labels.ctypes.data,
            labels.itemsize,
            self.affine.ctypes.data,
        )
        _checked(status, self.base)
        require(np.isfinite(self.affine).all(), "Non-finite affine data")
        require(labels[0] == labels[1], "Different crossing words at the base")
        self.word = labels[0]
        require(self.base[0, 22] == self.base[1, 22] > 0, "Different base section indices")
        self.peak = int(self.base[0, 22])
        self.affine.flags.writeable = self.base.flags.writeable = False
        speed = self.base[:, 28:].reshape(2, 2, 2)
        speed = np.concatenate((speed, -speed.sum(axis=1, keepdims=True)), axis=1)
        self.brake = float(np.max(np.linalg.norm(speed, axis=2)))
        self.time_gap = float(np.max(abs(self.base[:, 20] / self.seed[2] - 1)))
        require(
            self.brake <= 1e-7 and self.time_gap <= 1e-8, "Quarter-period brake test failed"
        )

    def residuals(self, offsets, delayed=False):
        delta = np.require(offsets, dtype=np.float64, requirements=["C", "A"])
        require(
            delta.ndim == 2
            and delta.shape[1] == 4
            and 0 < len(delta) <= 4096
            and np.isfinite(delta).all(),
            "Invalid section offsets",
        )
        rows = np.empty((len(delta), 2, 32))
        labels = np.zeros((len(delta), 2), dtype="S256")
        status = _function(True)(
            *self.seed,
            rows.ctypes.data,
            labels.ctypes.data,
            labels.itemsize,
            None if delayed else self.affine.ctypes.data,
            delta.ctypes.data,
            len(delta),
        )
        _checked(status, rows)
        require((labels == self.word).all(), "A Fourier sample changed crossing word")
        require((rows[:, :, 22] == self.peak).all(), "A Fourier sample changed maximum index")
        z = rows[:, :, :4]
        if delayed:
            jac = self.base[:, 4:20].reshape(2, 4, 4)
            z = z - self.base[:, :4] - np.einsum("bi,pji->bpj", delta, jac)
        return (
            z,
            float(np.min(rows[:, :, 21])),
            float(np.max(abs(rows[:, :, 20] / self.seed[2] - 1))),
        )


def _series(section, a, b, theta, v, radius, levels, delayed, shift):
    lam = np.exp(1j * theta)
    ra = _REVERSAL[:, None] * a
    m0, m2 = b - ra, b - lam**2 * ra
    require(
        max(np.linalg.cond(m0), np.linalg.cond(m2)) < 1e10,
        "Ill-conditioned quadratic equations",
    )
    left = np.linalg.svd(b - lam * ra)[0][:, -1]
    den = np.vdot(left, 1j * lam * (ra @ v))
    require(abs(den) > 1e-9, "Unresolved first harmonic")
    z = np.exp(2j * np.pi * (np.arange(N) + shift) / N)[:, None]

    def coefficient(values, k):
        pair = values[:, 1] - lam**k * values[:, 0] * _REVERSAL
        return np.mean(z ** (-k) * pair, axis=0)

    def project(values, h):
        return 2 * np.vdot(left, coefficient(values, 1)) / (h**3 * den)

    rows = []
    for i in range(levels):
        h = math.ldexp(radius, -i)
        offsets = h * (z * v).real
        raw, minimum, gap = section.residuals(offsets, delayed)
        c0 = np.linalg.solve(m0, -coefficient(raw, 0).real) / h**2
        c2 = np.linalg.solve(m2, -2 * coefficient(raw, 2)) / h**2
        corrected = offsets + h**2 * (c0 + (z**2 * c2).real)
        bent, minimum2, gap2 = section.residuals(corrected, delayed)
        beta = project(bent, h)
        control = project(raw, h)
        require(np.isfinite([beta, control]).all(), "Non-finite Fourier result")
        rows.append(
            dict(
                radius=h,
                beta=[float(beta.real), float(beta.imag)],
                without_quadratic=float(control.real),
                sampled_clearance=min(minimum, minimum2),
                relative_time_gap=max(gap, gap2),
            )
        )
    return rows


def _summary(beta):
    """Use both last pairs and both phase shifts. Never select a favourable pair."""
    extrap = (4 * beta[:, 1:] - beta[:, :-1]) / 3
    last = extrap[:, -2:]
    estimate = float(np.mean(last[:, -1].real))
    gaps = dict(
        phase=float(np.max(abs(last[0] - last[1]))),
        radius=float(np.max(abs(last[:, 0] - last[:, 1]))),
        imaginary=float(np.max(abs(last.imag))),
    )
    limit = TOLERANCE * abs(estimate)
    resolved = abs(estimate) > 1e-8 and max(gaps.values()) <= limit
    return dict(
        status="numerical" if resolved else "inconclusive",
        beta=estimate if resolved else None,
        diagnostic_limit=limit,
        gaps=gaps,
        extrapolations=[[[float(x.real), float(x.imag)] for x in row] for row in extrap],
    )


def analyze(record, *, radius=0.006, levels=6, delayed=False):
    """Return a JSON-compatible report for one seed, in unit-vector normalization."""
    require(type(levels) is int and 3 <= levels <= 9, "Use 3 to 9 levels")
    require(type(radius) in (int, float) and 1e-8 <= radius <= 0.1, "Invalid starting radius")
    require(type(delayed) is bool, "Invalid subtraction mode")
    vx, vy, period = _read(record)
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        section = _Section(vx, vy, period)
        diagnostics = {}
        a, b, theta, v = _centre(section.base, diagnostics)
        series = [_series(section, a, b, theta, v, radius, levels, delayed, s) for s in SHIFTS]
        beta = np.array([[complex(*point["beta"]) for point in grid] for grid in series])
        return dict(
            **_summary(beta),
            mode="delayed" if delayed else "centered",
            seed=dict(vx=vx, vy=vy, T=period),
            spectrum=diagnostics,
            unit_mode=[[float(x.real), float(x.imag)] for x in v],
            quarter_syzygy=section.word.decode("ascii"),
            maximum_index=section.peak,
            section_charts=section.base[:, :4].tolist(),
            section_jacobians=section.base[:, 4:20].reshape(2, 4, 4).tolist(),
            max_brake_speed=section.brake,
            relative_time_error=section.time_gap,
            angles=N,
            shifts=list(SHIFTS),
            sampled_flights=2 * 2 * N * levels * len(SHIFTS),
            series=series,
        )


def main():
    ap = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    ap.add_argument("input", type=Path)
    ap.add_argument(
        "--row", type=int, help="CSV data row or JSONL physical line, starting at 1"
    )
    ap.add_argument("--radius", type=float, default=0.006)
    ap.add_argument("--levels", type=int, default=6)
    ap.add_argument("--delayed", action="store_true", help="Subtract after binary64 export")
    ap.add_argument("-o", "--output", type=Path)
    args = ap.parse_args()
    if args.output and args.output.exists():
        raise FileExistsError("Choose a new output path")
    record, raw = read_input(args.input, args.row)
    require(isinstance(record, dict), "Expected an Euler seed")
    record = {k: str(x) if isinstance(x, Decimal) else x for k, x in record.items()}
    if isinstance(record.get("masses"), list):
        record["masses"] = [
            1 if isinstance(x, Decimal) and x == 1 else x for x in record["masses"]
        ]
    result = analyze(record, radius=args.radius, levels=args.levels, delayed=args.delayed)
    result["input_sha256"] = sha256(raw).hexdigest()
    data = json.dumps(result, indent=2, allow_nan=False)
    if args.output:
        with args.output.open("x", encoding="utf-8") as stream:
            print(data, file=stream)
    else:
        print(data)
    return 0 if result["status"] == "numerical" else 1


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (
        ArithmeticError,
        BuildError,
        OSError,
        TypeError,
        ValueError,
        csv.Error,
        np.linalg.LinAlgError,
    ) as exc:
        raise SystemExit(f"Inconclusive: {exc}") from exc
