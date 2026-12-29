"""Replay nine numerical illustrations with the Trisolaris Cartesian integrator.

Adapted from the MIT-licensed Trisolaris computation by Konstantin Maltsev.
AI assistance by Astra 6.2, Astra 6.3, Sol 6.2 and OpenAI Codex.
"""

import ctypes as C
import gzip
import hashlib
import json
import math
import sys
import subprocess
import tempfile
from decimal import Decimal as D, getcontext
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.interpolate import BPoly

if (
    __name__ != "__main__"
    or not __debug__
    or sys.argv[2:] not in ([], ["--half-step"])
    or len(sys.argv) < 2
):
    raise SystemExit("Usage: python3 -IB render.py NEW_OUTPUT_DIRECTORY [--half-step]")

SRC = Path(__file__).resolve().parent
BASE = SRC / "inputs"
TARGET = Path(sys.argv[1])
TARGET.mkdir()
getcontext().prec = 75
refine_clock = "--half-step" in sys.argv

with tempfile.TemporaryDirectory() as folder:
    dylib = Path(folder) / "sample.so"
    libflag = "-dynamiclib" if sys.platform == "darwin" else "-shared"
    subprocess.run(
        [
            "c++",
            "-O3",
            "-std=c++17",
            "-fPIC",
            "-fno-fast-math",
            "-ffp-contract=off",
            libflag,
            SRC / "sample.cpp",
            "-o",
            dylib,
        ],
        check=True,
    )
    f = C.CDLL(str(dylib)).sample_leg


def require(ok, message):
    if not ok:
        raise ValueError(message)


def pair(x):
    hi = float(x)
    return hi, float(x - D.from_float(hi))


def launch(node, energy, right):
    a, b, u, v, t0, t1 = map(D.from_float, node)
    require(
        t0 > 0
        and t1 > 0
        and all(type(v) in (float, int) and math.isfinite(v) for v in node),
        "invalid arc",
    )
    c = -a - b
    require(a < c < b, "Euler order")
    # Total L = (a-c) v + (b-c) w = 0. Use the positive velocity root.
    w = -(a - c) * v / (b - c)
    available = energy + 1 / (b - a) + 1 / (c - a) + 1 / (b - c)
    speed = (available - v * v - w * w - v * w - D("0.75") * u * u).sqrt() - u / 2
    pos = [a, b, c]
    vel = [u, v, speed, w, -u - speed, -v - w]
    if right:
        pos = [-b, -a, -c]
        vel = [speed, w, u, v, -u - speed, -v - w]
    fields = [z for p in pos for z in (p, D(0))] + vel + [t1 if right else t0, energy]
    return (C.c_double * 28)(*(v for x in fields for v in pair(x)))


def coords(record):
    require(
        len(record) == 3
        and all(
            len(p) == 2 and all(math.isfinite(float(t)) for t in p) for p in record
        ),
        "invalid coordinates",
    )
    return [complex(float(x), float(y)) for x, y in record]


d, p = C.c_double, C.c_void_p
f.argtypes = [p, d, d, p, p, p, C.c_int]
f.restype = C.c_int
buf = np.empty((24001, 13), dtype=np.float64)


energy_checks = []


def propagate(raw):
    out = (d * 18)()
    word = C.create_string_buffer(256)
    result = f(
        raw,
        (0.065 if refine_clock else 0.13),
        2e-23,
        out,
        word,
        buf.ctypes.data,
        len(buf),
    )
    if result:
        raise ValueError(result)
    # Use the native compensated residual before converting positions to
    # binary64 and subtracting two nearly equal positions in global axes.
    scale = -(raw[26] + raw[27])
    assert scale > 0 and 0 <= out[13] / scale < 1e-11
    energy_checks.append(out[13] / scale)
    t = buf[: int(out[16]) + 1, 0].copy()
    data = buf[: len(t), 1::2] + 1j * buf[: len(t), 2::2]
    q, v = data[:, :3], data[:, 3:]
    assert np.max(np.abs(q.sum(axis=1))) < 1e-10 and np.all(np.diff(t) > 0)
    return t, q, v


def parent(i):
    rec = json.loads((BASE / f"S{i:04}.json").read_text())["inputs"]
    v, w, T = map(D, [rec["vx"], rec["vy"], rec["T"]])
    E = 3 * (v * v + w * w) - D("2.5")
    raw = (d * 28)(
        *(
            z
            for a in [-1, 0, 1, 0, 0, 0, v, w, v, w, -2 * v, -2 * w, T / 4, E]
            for z in pair(D(a))
        )
    )
    t, q, u = propagate(raw)
    assert np.max(np.abs(u[-1])) < 1e-9, np.abs(u[-1])
    q = np.concatenate([q[::-1], -q[1:][:, [1, 0, 2]]])
    u = np.concatenate([-u[::-1], -u[1:][:, [1, 0, 2]]])
    t = np.concatenate([t[-1] - t[::-1], t[-1] + t[1:]])
    return t, q, u, float(-E)


def dyadic(value):
    m, e = map(int, value.split(":"))
    return Fraction(m) * Fraction(2) ** e


def stored_period(code):
    raw = (BASE / (code + ".json")).read_bytes().rstrip(b"\n")
    record = json.loads(raw)
    if "_" in code:
        with gzip.open(BASE / (code + ".json.gz")) as file:
            cert = json.load(file)
        assert cert["id"] == record["id"] == code
        assert cert["input_sha256"] == hashlib.sha256(raw).hexdigest()
        assert cert["witness"]["status"] == "local_inclusion"
        lo, hi = map(dyadic, cert["witness"]["T_star"])
    else:
        assert record["status"] == "local_interval_inclusion"
        assert record["result"]["full_period_is_least"]
        lo, hi = map(Fraction, record["result"]["enclosures"]["T_star"])
    assert 0 < lo <= hi
    assert round(lo, 11) == round(hi, 11)
    return float(round(lo, 11))


def child(name):
    row = json.loads((BASE / (name + ".json")).read_text())
    energy = D.from_float(float(row["energy"]))
    release = np.array(coords(row["q0"]))
    first, vel = release, np.zeros(3, dtype=complex)
    blocks = []
    largest = 0
    time = 0
    for j, node in enumerate(row["arcs"]):
        for right in (False, True):
            t, q, v = propagate(launch(node, energy, right))
            if (j + int(right)) % 2:
                q, v = -q[:, [1, 0, 2]], -v[:, [1, 0, 2]]
            if not right:
                q, v, t = q[::-1], -v[::-1], t[-1] - t[::-1]
                rot = (first[1] - first[0]) / (q[0, 1] - q[0, 0])
                rot /= abs(rot)
            q *= rot
            v *= rot
            largest = max(largest, np.max(abs(q[0] - first)), np.max(abs(v[0] - vel)))
            first, vel = q[-1], v[-1]
            blocks.append((time + t[:-1], q[:-1], v[:-1]))
            time += t[-1]
    blocks.append(([time], first[None], vel[None]))
    largest = max(
        largest, np.max(abs(vel)), np.max(abs(first - np.array(coords(row["q_stop"]))))
    )
    assert largest < 1e-8
    print("terminal or seam residual in source units", largest)
    t, q, v = [np.concatenate(li) for li in zip(*blocks)]
    return t, q, v, float(-energy)


def generate(code, turn, n=4096):
    energy_checks.clear()
    number = int(code[1:5])
    custom = "_" in code
    t, q, v, e = child(code) if custom else parent(number)
    T = t[-1] * 2 * e**1.5
    ref = stored_period(code)
    assert abs(T / float(ref) - 1) < 1e-12
    rotation = np.exp(1j * np.deg2rad(turn))
    q = q * rotation * e
    v = v * rotation / math.sqrt(e)
    t = t * e**1.5
    assert max(np.max(abs(v[0])), np.max(abs(v[-1]))) < 1e-7
    vv = np.sum(abs(v) ** 2, axis=1) / 2
    d = q[:, [1, 2, 0]] - q
    U = np.sum(1 / abs(d), axis=1)
    energy_error = np.max(abs(vv - U + 1))
    # A separate conditioning-aware diagnostic on rounded samples. For
    # U=1/|x-y| the first-order loss is bounded by (|dx|+|dy|)/|x-y|^2.
    # The safety factor covers the coordinate rotation, scaling and energy sum.
    # This is a sampling diagnostic, not a rigorously directed error bound.
    mags = abs(q)
    sensitivity = np.sum((mags + mags[:, [1, 2, 0]]) / abs(d) ** 2, axis=1)
    limit = 1.0e-11 + 32 * np.finfo(float).eps * (vv + U + sensitivity)
    assert np.max(abs(q.sum(axis=1))) < 1e-9
    assert np.all(np.abs(vv - U + 1) < limit)
    assert 0 < abs(d).min() and np.all(np.isfinite(limit))
    e1 = d / abs(d) ** 3
    acc = e1 - e1[:, [2, 0, 1]]
    # Interpolate all labels on the same time grid with endpoint q, v, a.
    poly = BPoly.from_derivatives(t, np.stack([q, v, acc], axis=1))

    def pos(i):
        return poly(i * (T / n))

    scale = max(np.ptp(q.real), np.ptp(q.imag))
    ticks = np.arange(n // 2 + 1, dtype=float)
    u = ticks.copy()
    # Test the original solver mesh against every candidate chord as well.
    # This catches a sharp pass that falls between the three interior probes.
    # Dyadic refinement preserves exact symmetry of all stored timestamps.
    close = np.min(abs(d), axis=1)
    near = close < 2.0e-5
    for _ in range(36):
        z = pos(u)
        h = np.diff(u)
        tests = np.array([0.25, 0.5, 0.75])[:, None]
        dev = np.abs(
            pos(u[:-1] + tests * h) - z[:-1] - tests[..., None] * np.diff(z, axis=0)
        ).max(axis=(0, 2))
        dist = np.min(np.abs(z - z[:, [1, 2, 0]]), axis=1)
        refine = (dev > scale * 0.00024) | (
            np.max(abs(np.diff(z, axis=0)), axis=1)
            > np.minimum(dist[1:], dist[:-1]) * 0.21
        )
        if np.any(near):
            sample = t[near] / (T / n)
            seg = np.clip(np.searchsorted(u, sample, side="right") - 1, 0, len(h) - 1)
            fraction = ((sample - u[seg]) / h[seg])[:, None]
            chord = z[seg] + fraction * (z[seg + 1] - z[seg])
            losses = np.max(np.abs(chord - q[near]), axis=1)
            hidden = losses > 0.002 * close[near]
            refine[seg[hidden]] = True
        if not refine.any():
            break
        u = np.sort(np.concatenate([u, u[:-1][refine] + h[refine] / 2]))
    assert not refine.any()
    assert np.max(dev) / scale < 0.00025
    # Validate against the original states on the accepted adaptive mesh.
    qres = np.stack([np.interp(t, u * (T / n), a) for a in z.T], axis=1)
    gap = np.max(abs(qres - q)) / scale
    assert gap < 0.0004
    if np.any(near):
        ratio = np.max(np.abs(qres[near] - q[near]), axis=1) / close[near]
        assert ratio.max() < 0.0021
        print(f"near-pass relative discrepancy {ratio.max():.3g}")

    def flatten(z):
        return np.round(np.stack([z.real, z.imag], axis=-1).reshape(-1, 6), 8)

    points = flatten(np.concatenate((pos(ticks), pos(ticks[-2::-1]))))
    extra = u[u != np.floor(u)]
    extras = np.concatenate([extra, n - extra[::-1]])
    detail = np.column_stack([extras, flatten(pos(np.minimum(extras, n - extras)))])
    # All stops are included once except the initial stop repeated at T.
    assert np.all(points[0] == points[-1])
    desc = (
        f"A Trisolaris continuation from Sofia row {number}. "
        if custom
        else f"Symmetric Euler start, Sofia row {number}. "
    ) + "Three equal masses in the plane, from rest to rest and back."
    source = (
        f"Trisolaris orbit atlas · {code}"
        if custom
        else f"Hristov et al. (2025) · Sofia Euler row {number}"
    )
    report = dict(
        name=code,
        description=desc,
        source=source,
        period=ref,
        masses=[1, 1, 1],
        points=points.tolist(),
        detail=detail.tolist(),
    )
    ratio = np.ptp(z.real) / np.ptp(z.imag)
    print(
        f"{code}: P={ref}, detail={2 * len(extra)}, native energy residual={max(energy_checks):.3g}, binary64 residual={energy_error:.3g}, relative display discrepancy={gap:.3g}, minimum sampled distance={abs(d).min():.3g}"
    )
    out = TARGET / (code.lower() + ".json")
    out.write_text(json.dumps(report, separators=(",", ":"), allow_nan=False) + "\n")
    c = (z.real.max() + z.real.min()) / 2 + 1j * (z.imag.max() + z.imag.min()) / 2
    width = 1000
    height = round(960 / ratio + 40)
    z = (z - c).conjugate() * 960 / np.ptp(z.real) + width / 2 + 1j * height / 2
    svg = f'<svg xmlns="http://www.w3.org/2000/svg" role="img" viewBox="0 0 {width} {height}"><title>{code} · Three equal masses</title>'
    svg += '<g stroke-width="1.4" stroke-linejoin="round" stroke-linecap="round" fill="none">'
    for color, s in zip(["#ac725a", "#577498", "#6e9484"], z.T):
        path = " ".join(f"{a.real:.2f},{a.imag:.2f}" for a in s)
        svg += f'<polyline points="{path}" stroke="{color}"/>'
    svg += "</g></svg>\n"
    out.with_suffix(".svg").write_text(svg)


for code, turn in [
    ("S1367", 0),
    ("S0919", 0),
    ("S0002", 90),
    ("S0068", 42),
    ("S0028_10_7_1", 72),
    ("S0002_15_8_-1", 29),
    ("S0068_7_3_1", 18),
    ("S1367_5_2_1", 8),
    ("S0919_9_1_1", 145),
]:
    generate(code, turn, 8192 if "_" in code else 4096)
