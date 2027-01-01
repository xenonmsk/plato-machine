"""Find a numerical centre and enclose flights of a submitted shooting record."""

from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from subprocess import run

import numpy as np
from contraction import fields
from flows import BIN, enclose_base
from geometry import S, require
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

RADIUS = S // 10**24
# Scale offset relative to 197 fractional bits, tile length and Taylor orders.
SEGMENT_SETTINGS = {
    "segments": (0, 22, 24, 42),
    "extended": (32, 14, 28, 52),
    "narrow": (88, 14, 31, 64),
}
METHODS = ("direct", *SEGMENT_SETTINGS)


def radius_for(method):
    require(method in METHODS, "Unknown interval kernel")
    if method == "narrow":
        return S // 10**34
    return S // 10**28 if method == "extended" else RADIUS


def _coarsen(row, shift=32):
    """Cover a higher-precision packet on the common grid, also rounding clearance down."""
    step = 1 << shift
    require(len(row) in (78, 38) and min(row[3::2]) >= 0, "Invalid wide packet")
    out = [row[0], row[1] // step]
    for j in range(2, len(row), 2):
        mid, extra = divmod(row[j], step)
        out.extend((mid, (extra + row[j + 1] + step - 1) // step))
    return out


def scaled(value):
    return Fraction(str(value)) * S


def execute(program, args):
    path = BIN / program
    if not path.is_file():
        raise FileNotFoundError(f"Run bash verification/build.sh first (missing {program})")
    line = " ".join(map(str, args)) + "\n"
    return run([str(path)], input=line, capture_output=True, text=True)


def polish(record, workers, method="direct"):
    """Modified Newton with fixed times as unknowns. No inclusion claims."""
    root = {
        "E": int(scaled(record["energy"]) / 2**96) << 96,
        "X": [[int(scaled(x)) for x in row] for row in record["arcs"]],
    }
    extra = 0 if method == "direct" else SEGMENT_SETTINGS[method][0]
    program = "polish_" + method if extra else "polish"
    m = len(root["X"])
    n = 6 * m

    def coefficients(order, step, derivative):
        def approximate(i):
            args = [int(derivative), order, step, root["E"], i % 2, *root["X"][i // 2]]
            if extra:
                args[3] <<= extra
                args[5:] = [x << extra for x in args[5:]]
            proc = execute(program, args)
            require(proc.returncode == 0, f"Numerical flight {i} failed: {proc.stderr.strip()}")
            values = list(map(int, proc.stdout.split()))
            if extra:
                values = [v >> extra for v in values]
            require(len(values) == (30 if derivative else 10), "Invalid numerical output")
            # Reuse the verified indexing of the five fields. Ignore all radii.
            return [0] * (18 if derivative else 0) + [a for v in values for a in (v, 0)]

        with ThreadPoolExecutor(workers) as pool:
            rows = list(pool.map(approximate, range(2 * m)))
        return fields(rows, derivative, m)

    i, j, v, _ = zip(*coefficients(22, 0.155, True))
    matrix = coo_matrix(([x / S for x in v], (i, j)), shape=(n, n))
    lu = splu(matrix.tocsc())
    settings = [(25, 0.12), (34, 0.092), (39, 0.079), (41, 0.07), (45, 0.064)]
    if method == "narrow":
        settings.extend([(49, 0.057), (52, 0.053)])
    for order, step in settings:
        f = [0] * n
        for i, _, a, _ in coefficients(order, step, False):
            f[i] += a
        shift = lu.solve(np.array([x / S for x in f])).reshape(m, 6)
        norm = float(np.abs(shift).max())
        require(norm < 1e-5, "Unstable shooting correction")
        for row, delta in zip(root["X"], shift, strict=True):
            for j, x in enumerate(delta):
                row[j] -= int(x * S)
        if norm < (1e-40 if method == "narrow" else 1e-27):
            break
    return root


def enclosures(root, workers, method):
    """Integrate independently of the numerical centre finder."""
    if method == "direct":
        return enclose_base({"base": root, "radius": RADIUS}, workers)
    radius = radius_for(method)
    extra, tile, nbox, npoint = SEGMENT_SETTINGS[method]
    program = "segments_" + method if extra else "segments"
    size = 2 * len(root["X"])

    def flight(i):
        endpoint = int(i == 0 or i == size - 1)
        params = [radius, root["E"], i % 2, endpoint, *root["X"][i // 2]]
        if extra:
            params[0] <<= extra
            params[1] <<= extra
            params[4:] = [x << extra for x in params[4:]]
        for factor in (0.04, 0.03, 0.022, 0.017):
            result = execute(program, [tile, nbox, npoint, factor, *params])
            if result.returncode == 0:
                break
            if result.returncode != 2:
                raise RuntimeError(f"Abnormal termination in flight {i}")
        else:
            raise ValueError(f"Segment enclosure failed in flight {i}: {result.stderr.strip()}")
        box, point, word = result.stdout.splitlines()
        require(word.startswith("0"), "Invalid crossing header")
        b, p = list(map(int, box.split())), list(map(int, point.split()))
        if extra:
            b, p = _coarsen(b, extra), _coarsen(p, extra)
        return b, p, word[1:]

    with ThreadPoolExecutor(workers) as pool:
        box, point, words = zip(*pool.map(flight, range(size)))
    return dict(box=list(box), point=list(point), crossings=list(words))
