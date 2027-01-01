"""Two numerical searches for symmetric unit-mass free-fall solutions."""

import ctypes
import math
import threading
from decimal import Decimal as D
from decimal import getcontext
from pathlib import Path

import numpy as np

BUILD = Path(__file__).resolve().parent / "build"
CAP = 6000
LIMIT = 120
SCALE_MIN = 1e-7
TRUST = 0.06
THRESHOLD = 0.35
_tls = threading.local()


class Rejected(Exception):
    pass


def require(ok, why):
    if not ok:
        raise Rejected(why)


def engine(bits):
    name = f"flow{bits}"
    if not hasattr(_tls, name):
        lib = ctypes.CDLL(str(BUILD / (name + ".so")))
        fn = lib.integrate
        fn.argtypes = [ctypes.c_char_p]
        fn.restype = ctypes.c_char_p
        setattr(_tls, name, fn)
    return getattr(_tls, name)


def scale(x, y):
    return 5 / 2 - 3 * (x * x + y * y)


def inside(x, y):
    return 0 < x < 1 and 0 < y < 1 and scale(x, y) > SCALE_MIN


def horizon(x, y):
    return LIMIT / (4 * scale(x, y) ** 1.5)


def call(x, y, t, mode, derivative=False, peak=0, bits=128, factor=None):
    scale_int = 1 << bits
    args = [round(a * scale_int) for a in (x, y, t)]
    args.extend(
        [
            mode,
            int(derivative),
            peak,
            CAP * (5 if mode == 2 else 1),
            factor or (0.12 if bits == 128 else 0.105),
        ]
    )
    line = engine(bits)(" ".join(map(str, args)).encode()).decode()
    require(line and line[0] != "!", line[1:] or "empty")
    data = line.split()
    require(float(data[1]) > 1e-9, "small_distance")
    return int(data[0]), float(data[1]), int(data[2]), data[3:]


def scan(item):
    i, j, level, method = item
    step = 3 / 2**level
    x, y = i * step, j * step
    try:
        n, clear, peaks, values = call(x, y, horizon(x, y), int(method == "trisolaris"))
        ts = list(map(float, values))
        require(all(math.isfinite(a) for a in ts), "invalid_event")
        return dict(
            i=i,
            j=j,
            level=level,
            steps=n,
            clearance=clear,
            events=[[u, v] for u, v in zip(ts[::2], ts[1::2], strict=True)],
        )
    except Rejected as exc:
        return dict(i=i, j=j, level=level, error=str(exc), events=[])


def spatial(u):
    return np.vstack([u, -u[:2] - u[2:]])


def accelerations(q):
    z = q.reshape(3, 2)
    d = z[None, :, :] - z[:, None, :]
    r = np.linalg.norm(d, axis=2)
    np.fill_diagonal(r, 1)
    return (d / r[:, :, None] ** 3).sum(axis=1).ravel()


def evaluate(a, peak):
    x, y, t = a
    require(inside(x, y) and t > 0, "outside")
    if peak:
        span = horizon(x, y)
        _, _, _, z = call(x, y, span, 1, True, peak)
        require(bool(z), "lost_section")
    else:
        _, _, _, z = call(x, y, t, 2, True)
    row = np.array([int(w) / 2**128 for w in z])
    time = row[0]
    s = row[1:].reshape(8, 3)
    q, v = spatial(s[:4]), spatial(s[4:])
    acc = accelerations(q[:, 0])
    speed = v[:, 0]
    matrix = v[:, 1:]
    if peak:
        # Continue a fixed zero of the dilatation, including dt/dv.
        slope = speed @ speed + q[:, 0] @ acc
        require(slope < -1e-12, "grazing")
        dt = -(speed @ q[:, 1:] + q[:, 0] @ matrix) / slope
        matrix = matrix + np.outer(acc, dt)
        energy = scale(x, y)
        matrix = (matrix + np.outer(speed, 3 * a[:2] / energy)) / math.sqrt(energy)
        speed = speed / math.sqrt(energy)
    else:
        matrix = np.column_stack((matrix, acc))
    require(np.isfinite(matrix).all(), "nonfinite_matrix")
    return time, speed, matrix


def proposal_norm(a, peak):
    """State-only rejection filter for backtracking on both branches."""
    x, y, t = a
    require(inside(x, y) and t > 0, "outside")
    _, _, _, raw = call(x, y, horizon(x, y) if peak else t, 3 if peak else 2, False, peak)
    require(bool(raw), "lost_section")
    u = np.array([int(v) / 2**128 for v in raw[5:]])
    speed = np.r_[u, -u[:2] - u[2:]]
    if peak:
        speed /= math.sqrt(scale(x, y))
    return np.linalg.norm(speed)


def qr(matrix, rhs):
    # Householder QR for a full-column-rank least squares problem.
    q, r = np.linalg.qr(matrix, mode="reduced")
    require(min(abs(np.diag(r))) > 1e-13, "rank")
    return np.linalg.solve(r, q.T @ rhs)


def correct(x, y, t, peak):
    start = np.array([x, y, t])
    a = start.copy()
    value = evaluate(a, peak)
    for iteration in range(17):
        a[2], rhs, jac = value
        step = qr(jac, rhs)
        norm = np.linalg.norm(rhs)
        require(np.isfinite(step).all(), "nonfinite_step")
        if norm < 1e-8 and np.linalg.norm(step) < 1e-8:
            return a, iteration
        require(iteration < 16, "iteration_limit")
        if peak:
            size = np.linalg.norm(step)
            if size > 0.02:
                step *= 0.02 / size
        for n in range(7):
            fraction = 2.0 ** (-n)
            b = a.copy()
            b[: len(step)] -= fraction * step
            if np.linalg.norm(b[:2] - start[:2]) > TRUST or not inside(*b[:2]):
                continue
            if b[2] <= 1 or (not peak and b[2] > 1.1 * horizon(*b[:2])):
                continue
            try:
                # Rejected shorter steps do not need variational columns.
                # Recompute promising steps with all derivatives as before.
                if n and proposal_norm(b, peak) >= (1 - 1e-4 * fraction) * norm:
                    continue
                new = evaluate(b, peak)
            except Rejected:
                continue
            if np.linalg.norm(new[1]) < (1 - 1e-4 * fraction) * norm:
                a, value = b, new
                break
        else:
            raise Rejected("no_descent")
    raise Rejected("iteration_limit")


def norm(v):
    return sum(x * x for x in v).sqrt()


def least_squares(matrix, rhs):
    """Decimal Householder reflections for the final Newton corrections."""
    a = [[*row, r] for row, r in zip(matrix, rhs, strict=True)]
    for j in range(3):
        v = [row[j] for row in a[j:]]
        length = norm(v)
        require(length > D("1e-45"), "rank")
        v[0] += length if v[0] >= 0 else -length
        denom = sum(x * x for x in v)
        for col in range(j, 4):
            m = 2 * sum(row[col] * x for row, x in zip(a[j:], v)) / denom
            for row, x in zip(a[j:], v):
                row[col] -= m * x
    sol = [D(0)] * 3
    for i in range(2, -1, -1):
        sol[i] = (a[i][3] - sum(a[i][j] * sol[j] for j in range(i + 1, 3))) / a[i][i]
    return sol


def reconstruct(rows):
    return rows + [[-x - y for x, y in zip(rows[i], rows[i + 2])] for i in (0, 1)]


def precise(a, bits, full=False, der=True):
    x, y, t = a
    _, clear, _, raw = call(x, y, t, 2, der, bits=bits)
    data = [D(int(v)) / (1 << bits) for v in raw[1:]]
    cols = 3 if der else 1
    vectors = [data[i : i + cols] for i in range(0, len(data), cols)]
    q, v = reconstruct(vectors[:4]), reconstruct(vectors[4:])
    pos = [row[0] for row in q]
    vel = [row[0] for row in v]
    acc = [D(0)] * 6
    lengths = []
    for k in range(3):
        i = 2 * k
        j = (i + 2) % 6
        delta = [pos[j + n] - pos[i + n] for n in (0, 1)]
        r = norm(delta)
        lengths.append(r)
        for n, z in enumerate(delta):
            acc[i + n] += z / r**3
            acc[j + n] -= z / r**3
    jac = [[*row[1:], w] for row, w in zip(v, acc)]
    if full:
        p0 = list(map(D, [-1, 0, 1, 0, 0, 0]))
        v0 = [x, y, x, y, -2 * x, -2 * y]
        if der:
            for i, r in enumerate(jac):
                r[i % 2] -= 1 if i < 4 else -2
        rhs = [r - s for r, s in zip(pos + vel, p0 + v0)]
        jac = [[*row[1:], w] for row, w in zip(q, vel)] + jac
    else:
        rhs = vel
    lengths.sort()
    return rhs, jac, [z / lengths[-1] for z in lengths[:-1]], clear


def final(a):
    # The two searches use one identical finalizer, including full-period testing.
    getcontext().prec = 94
    start = [D.from_float(float(w)) for w in a]
    a = start.copy()
    corrections = []
    for bits, target, limit in ((128, D("1e-18"), 5), (256, D("1e-43"), 5)):
        for _ in range(limit):
            rhs, jac, shape, clear = precise(a, bits)
            residual = norm(rhs)
            if residual <= target:
                break
            step = least_squares(jac, rhs)
            require(norm(step) < D("1e-5"), "excess_correction")
            a = [w - z for w, z in zip(a, step)]
            corrections.append(bits)
        else:
            raise Rejected(f"quarter_{bits}")
    x, y, t = a
    e = D("2.5") - 3 * (x * x + y * y)
    require(e > 0 and t > 1 and 4 * t * e * e.sqrt() < 120, "period_window")
    # A lower odd multiple of a symmetric brake can be a repeated orbit.
    # Independently check earlier simultaneous stops from the Euler start.
    _, _, _, events = call(x, y, t, 1, bits=128)
    for when, speed in zip(events[::2], events[1::2]):
        if float(when) < float(t) * (1 - 1e-7) and float(speed) < 1e-6:
            raise Rejected("earlier_brake")
    w = [x, y, 4 * t]
    for k in range(3):
        full, mat, _, seen = precise(w, 256, full=True, der=k > 0)
        if norm(full) < D("1e-18"):
            break
        if k:
            change = least_squares(mat, full)
            require(norm(change) < D("1e-30"), "full_step")
            w = [u - v for u, v in zip(w, change)]
    else:
        full, _, _, seen = precise(w, 256, full=True, der=False)
    require(norm(full) < D("1e-18"), "full_return")
    if w != [x, y, 4 * t]:
        x, y, T = w
        t = T / 4
        e = D("2.5") - 3 * (x * x + y * y)
        rhs, _, shape, clear = precise([x, y, t], 256, der=False)
        residual = norm(rhs)
    ts = 4 * t * e * e.sqrt()
    require(0 < x and 0 < y and 1 < t and ts < 120 and residual < D("1e-32"), "final_gate")
    return dict(
        vx=str(x),
        vy=str(y),
        T=str(4 * t),
        T_star=str(ts),
        sides=list(map(str, shape)),
        brake=str(residual),
        closure=str(norm(full)),
        minimum=min(clear, seen),
        corrections=corrections,
        full_iteration=k,
    )


def attempt(item):
    try:
        a, k = correct(item["x"], item["y"], item["time"], item["peak"])
        result = final(a)
        distance = math.hypot(item["x"] - float(result["vx"]), item["y"] - float(result["vy"]))
        require(distance <= TRUST, "displacement")
        return dict(status="pass", iterations=k, distance=distance, root=result)
    except (Rejected, np.linalg.LinAlgError, ArithmeticError) as exc:
        return dict(status="reject", reason=str(exc))
