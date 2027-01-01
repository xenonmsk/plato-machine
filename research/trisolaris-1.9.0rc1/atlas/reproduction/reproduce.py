"""Numerically reconstruct a daughter orbit from an Euler table row and a phase pair.

Each solver uses the same 6m physical arc fields. The staged warm start keeps
compensated states with ordinary tangents. The final shooting evaluation uses
the full compensated solver for the staged and mixed paths. None of these
procedures by itself establishes existence or the least period.

Plato machine (by Konstantin Maltsev). AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2
"""

import argparse
import csv
import ctypes
import hashlib
import json
import math
import os
import shlex
import subprocess
import sys
import tempfile
from dataclasses import replace
from functools import lru_cache
from pathlib import Path

if __name__ == "__main__":
    for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[k] = "1"

import numpy as np
from scipy.sparse.linalg import splu

from trisolaris import seeds
from trisolaris._native import ConvergenceError

TABLE_HASH = "e93d789a7c1dff2931ff2772754d4072d464704ec35cb9f466274bfc5d2977d3"
KERNEL_HASH = "b0f09619ec1be58cba165fc3018f6f616d5842271a32c5d9325639efad86d442"


@lru_cache(maxsize=1)
def warm_kernel():
    source = Path(seeds.__file__).with_name("_flight.cpp").read_bytes()
    if hashlib.sha256(source).hexdigest() != KERNEL_HASH:
        raise ValueError("Expected the recorded _flight.cpp source")
    # Only this preliminary map estimates derivative columns in binary64.
    cpp = source.decode()
    changes = (
        ("    Real grad[inputs]{};", "    double grad[inputs]{};"),
        ("result.grad[i] = grad[i] * c;", "result.grad[i] = grad[i] * double(c);"),
        (
            "result.grad[i] = value * b.grad[i] + grad[i] * b.value;",
            "result.grad[i] = double(value) * b.grad[i] + grad[i] * double(b.value);",
        ),
        (
            "result.grad[i] = -grad[i] * result.value * result.value;",
            "result.grad[i] = -grad[i] * double(result.value) * double(result.value);",
        ),
        (
            "result.grad[i] = grad[i] / (result.value * 2);",
            "result.grad[i] = grad[i] / (double(result.value) * 2);",
        ),
    )
    for before, after in changes:
        if before not in cpp:
            raise ValueError("Unexpected derivative implementation")
        cpp = cpp.replace(before, after)
    with tempfile.TemporaryDirectory() as td:
        path = Path(td)
        (path / "stage.cpp").write_text(cpp)
        compiler = shlex.split(os.environ.get("CXX", "c++"))
        shared = "-dynamiclib" if sys.platform == "darwin" else "-shared"
        subprocess.run(
            [
                *compiler,
                "-O3",
                "-std=c++17",
                "-fPIC",
                "-fno-fast-math",
                "-ffp-contract=off",
                "-DCOMPENSATED",
                shared,
                path / "stage.cpp",
                "-o",
                path / "stage.so",
            ],
            check=True,
        )
        fn = ctypes.CDLL(str(path / "stage.so")).flights
    i, p, d = ctypes.c_int, ctypes.c_void_p, ctypes.c_double
    fn.argtypes = [i, p, p, d, d, p, i]
    fn.restype = i
    return fn


def warm(seed, nodes):
    nodes = np.require(nodes, dtype=np.float64, requirements=["C", "A"])
    y = np.empty((len(nodes), 2, 32))
    words = np.zeros((len(nodes), 2), dtype="S256")
    code = warm_kernel()(
        len(nodes),
        nodes.ctypes.data,
        y.ctypes.data,
        seed.energy,
        seed.quarter,
        words.ctypes.data,
        256,
    )
    if code or not np.isfinite(y).all():
        raise ConvergenceError("Warm-start integration failed")
    return y, words


def refine(seed, nodes, mode):
    if mode == "fixed-polish":
        return seeds._refine(seed, nodes)
    if mode == "binary-start":
        return seeds._refine(replace(seed, compensated=False), nodes)
    if mode not in ("staged-polish", "mixed-polish"):
        raise ValueError("Unexpected algorithm")
    staged = mode == "staged-polish"
    orbit = replace(seed, compensated=staged)
    full = False
    prior = math.inf
    for iteration in range(1, 18):
        y, labels = warm(orbit, nodes) if staged and not full else orbit.flights(nodes)
        residual, matrix = seeds._system(y)
        move = splu(matrix).solve(residual).reshape(-1, 4)
        delta = float(np.max(abs(move)))
        error = float(np.max(abs(residual)))
        amp = float(np.max(abs(nodes - orbit.base)))
        if not (
            math.isfinite(delta)
            and math.isfinite(error)
            and delta < min(0.15, 2 * amp)
            and amp > 1e-6
        ):
            raise ConvergenceError("Newton step left the local phase template")
        converged = delta < 1e-8 and error < 2e-9
        if converged and (full if staged else orbit.compensated):
            q0, q1, checks = seeds._stitch(y)
            checks.update(
                iterations=iteration,
                shape_residual=error,
                newton_step=delta,
                compensated=orbit.compensated,
            )
            return nodes, y, labels, q0, q1, checks
        if staged and converged:
            full = True
            continue
        if (
            not staged
            and not orbit.compensated
            and (delta < 3e-7 or (error < 1e-6 and error > 0.2 * prior))
        ):
            orbit = replace(orbit, compensated=True)
        full = iteration >= 10
        prior = error
        nodes = nodes - move
    raise ConvergenceError("Shooting iteration limit")


def generate(record, m, ell, sign, mode):
    if m < 3 or not 0 < ell < m or math.gcd(m, ell) != 1 or sign not in (-1, 1):
        raise ValueError("Require a reduced phase fraction and sign ±1")
    if mode == "standard":
        return seeds.generate_from_seed(record, m, ell, sign=sign)
    model, report = seeds._prepare(*seeds._read(record), 1)
    if model is None:
        raise ConvergenceError("Seed screen rejected this parent")
    initial = model.guess(m, ell, sign)
    nodes, y, labels, first, last, checks = refine(model.seed, initial, mode)
    deviation = float(
        np.linalg.norm(nodes - initial) / np.linalg.norm(initial - model.seed.base)
    )
    if not deviation < 0.5:
        raise ConvergenceError("Correction left the local phase template")
    total = 2 * math.fsum(y[:, :, 20].ravel())
    checks.update(
        relative_template_error=deviation,
        theta=model.theta,
        beta=model.beta,
        radius=model.radius(m, ell),
        trajectory=mode,
        changed_quarter_words=int((labels != report["quarter_syzygy"].encode()).sum()),
        source_quarter_word=report["quarter_syzygy"],
    )
    if mode != "binary-start":
        checks["initial_scale"] = 1.0
    return dict(
        id=f"{record['id']}_{m}_{ell}_{sign}",
        status="numerical",
        m=m,
        ell=ell,
        k=ell / 2,
        sign=sign,
        seed={k: v for k, v in record.items() if k != "id"},
        masses=[1, 1, 1],
        energy=repr(model.seed.energy),
        q0=seeds._pack(first),
        q_stop=seeds._pack(last),
        velocities_at_both=[[0, 0], [0, 0], [0, 0]],
        T=repr(total),
        Ts=repr(total * (-model.seed.energy) ** 1.5),
        arcs=np.column_stack((nodes, y[:, :, 20])).tolist(),
        syzygy=seeds._word(labels),
        diagnostics=checks,
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("table", type=Path, help="Sofia Euler table euler_100_4860.txt")
    cli.add_argument("manifest", type=Path, help="CSV containing branch identifiers and models")
    cli.add_argument("id", help="Candidate identifier")
    opt = cli.parse_args()
    raw = opt.table.read_bytes()
    if hashlib.sha256(raw).hexdigest() != TABLE_HASH:
        cli.error("Unexpected input table digest")
    with opt.manifest.open() as f:
        rows = [row for row in csv.DictReader(f) if row["id"] == opt.id]
    if len(rows) != 1:
        cli.error("Expected exactly one matching identifier")
    r = rows[0]
    n = int(r["parent_row"])
    if not 1 <= n <= 4860:
        cli.error("Invalid parent row")
    x, y, T = map(float, raw.splitlines()[n - 1].split()[:3])
    record = dict(vx=x, vy=y, T=T, id=f"S{n:04d}")
    candidate = generate(record, int(r["m"]), int(r["ell"]), int(r["sign"]), r["model"])
    data = json.dumps(candidate, sort_keys=True, separators=(",", ":"), allow_nan=False)
    if candidate["id"] != r["id"]:
        cli.error("Inconsistent phase parameters")
    print(data)
    if hashlib.sha256(data.encode()).hexdigest() != r["sha256"]:
        sys.exit("Different floating result. Verify the new output separately.")


if __name__ == "__main__":
    main()
