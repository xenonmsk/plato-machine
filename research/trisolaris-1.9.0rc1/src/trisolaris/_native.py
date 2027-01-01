"""Build and load the numerical flow without writing to the installation."""

from __future__ import annotations

import ctypes
import functools
import hashlib
import os
import platform
import shlex
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np


class ConvergenceError(ValueError):
    """An attempted orbit failed a numerical check."""


class BuildError(RuntimeError):
    """No usable local C++ library could be loaded or built."""


def _cache() -> Path:
    default = Path.home() / ("Library/Caches" if sys.platform == "darwin" else ".cache")
    root = Path(os.environ.get("XDG_CACHE_HOME") or default)
    if not root.is_absolute():
        root = default
    return root / "trisolaris"


def _compile(source_name: str, *, compensated=False, includes=(), samples_only=False):
    """Cache one architecture-specific shared library per source revision and build mode."""
    if os.name != "posix":
        raise BuildError("Use Linux, macOS, or a Linux environment under WSL.")
    source = Path(__file__).with_name(source_name)
    try:
        command = shlex.split(os.environ.get("CXX", "c++"))
    except ValueError as exc:
        raise BuildError("CXX must name a valid compiler command.") from exc
    if not command or not shutil.which(command[0]):
        raise BuildError("Install a C++17 compiler or set CXX to its executable.")
    flags = ["-std=c++17", "-O3", "-fPIC", "-fno-fast-math", "-ffp-contract=off"]
    if compensated:
        flags.append("-DCOMPENSATED")
    if samples_only:
        flags.append("-DSAMPLES_ONLY")
    flags.append("-dynamiclib" if sys.platform == "darwin" else "-shared")
    target = (sys.platform, platform.machine(), command, flags)
    digest = hashlib.sha256(repr(target).encode())
    for name in (source_name, *includes):
        content = source.with_name(name).read_bytes()
        digest.update(repr((name, len(content))).encode())
        digest.update(content)
    key = digest.hexdigest()
    cache = _cache()
    cache.mkdir(mode=0o700, parents=True, exist_ok=True)
    if cache.is_symlink() or cache.stat().st_uid != os.getuid() or cache.stat().st_mode & 0o022:
        raise BuildError(f"Expected a private, user-owned cache directory at {cache}.")
    library = cache / f"{source.stem.lstrip('_')}-{key}.so"
    if not library.exists():
        # Another process may be building the same version. Publish only complete files.
        with tempfile.TemporaryDirectory(dir=cache) as directory:
            binary = Path(directory) / "flight.so"
            build = subprocess.run(
                [*command, *flags, str(source), "-o", str(binary)],
                text=True,
                capture_output=True,
            )
            if build.returncode:
                raise BuildError("C++ compilation failed.\n" + build.stderr.strip())
            binary.replace(library)
    return ctypes.CDLL(str(library))


@functools.lru_cache(maxsize=4)
def _library(compensated=False, samples_only=False):
    function = _compile(
        "_flight.cpp", compensated=compensated, samples_only=samples_only
    ).flights
    function.argtypes = [
        ctypes.c_int,
        ctypes.c_void_p,
        ctypes.c_void_p,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_void_p,
        ctypes.c_int,
    ]
    function.restype = ctypes.c_int
    return function


def flow(nodes: np.ndarray, energy: float, workers: int) -> np.ndarray:
    """Return left/right endpoint charts and derivatives for each Euler node."""
    return _flights(nodes, energy, workers, 0.0)[0]


def seed_flow(
    nodes: np.ndarray,
    energy: float,
    workers: int,
    target: float,
    *,
    compensated=False,
    samples_only=False,
):
    """Locate the supplied quarter-period section, preserving long crossing sequences."""
    if not np.isfinite(target) or target <= 0:
        raise ConvergenceError("Invalid quarter period.")
    return _flights(nodes, energy, workers, target, compensated, samples_only)


def _flights(
    nodes: np.ndarray,
    energy: float,
    workers: int,
    target: float,
    compensated=False,
    samples_only=False,
):
    nodes = np.require(nodes, dtype=np.float64, requirements=["C", "A"])
    if nodes.ndim != 2 or nodes.shape[1] != 4 or not np.isfinite(nodes).all():
        raise ConvergenceError("Invalid shooting nodes.")
    result = np.empty((len(nodes), 2, 32))
    labels = np.zeros((len(nodes), 2), dtype="S256") if target else None
    fn = _library(compensated, compensated and samples_only)
    # Compensated flights are long enough to distribute even small batches.
    workers = min(workers, max(1, len(nodes) // (2 if compensated else 12)))
    stride = (len(nodes) + workers - 1) // workers

    def block(start: int) -> None:
        chunk = nodes[start : start + stride]
        status = fn(
            len(chunk),
            chunk.ctypes.data,
            result[start].ctypes.data,
            energy,
            target,
            labels[start].ctypes.data if labels is not None else None,
            labels.itemsize if labels is not None else 0,
        )
        if status == 1:
            raise ConvergenceError("Euler ordering or velocity branch lost.")
        if status:
            raise ConvergenceError("Failed to locate the required section crossing.")

    if workers == 1:
        block(0)
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for _ in pool.map(block, range(0, len(nodes), stride)):
                pass
    if not np.isfinite(result).all():
        raise ConvergenceError("Non-finite flow or variational derivative.")
    return result, labels
