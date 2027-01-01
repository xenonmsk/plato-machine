"""Reintegrate all short shooting legs and build the offline path previews.

The computation uses the numerical candidate even when a separate interval
witness is available. See paths.md for the display limits. No catalogue
coordinates are used as a trajectory, and no period-long flight is needed.

Plato machine (by Konstantin Maltsev). AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2.
"""

from __future__ import annotations

import argparse
import base64
import csv
import ctypes as C
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from decimal import localcontext
from pathlib import Path

import numpy as np
from cartesian import compare, coords, require

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
MAX_STEPS = 24000
FACTOR = 0.13
TOLERANCE = 2.0e-23
ID = re.compile(r"S[0-9]{4}_[0-9]+_[0-9]+_-?1\Z")


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def native(path):
    f = C.CDLL(str(path.resolve())).sample_leg
    d, p = C.c_double, C.c_void_p
    f.argtypes = [p, d, d, p, p, p, C.c_int]
    f.restype = C.c_int
    return f


class Capture:
    """Supply the midpoint checker's callback, recording only accepted states."""

    def __init__(self, f):
        self.kernel = f
        self.buffer = np.empty((MAX_STEPS + 1, 6), dtype=np.float64)
        self.legs = []

    def __call__(self, data, factor, tolerance, out, word):
        code = self.kernel(
            data, factor, tolerance, out, word, self.buffer.ctypes.data, len(self.buffer)
        )
        if code:
            return code
        samples = self.buffer[: int(out[16]) + 1]
        require(len(samples) >= 2 and np.isfinite(samples).all(), "Nonfinite or empty flight")
        require(
            np.array_equal(samples[0], data[:12:2]) and np.array_equal(samples[-1], out[:6]),
            "Endpoint capture mismatch",
        )
        q = samples[:, ::2] + 1j * samples[:, 1::2]
        v0 = np.array(data[12:24:2])
        v1 = np.array(out[6:12])
        self.legs.append((q, v0[::2] + 1j * v0[1::2], v1[::2] + 1j * v1[1::2]))
        return 0


def frame(start):
    """Fix the longest side and take the third vertex into the upper half-plane."""
    i, j = max(((0, 1), (1, 2), (2, 0)), key=lambda ij: abs(start[ij[0]] - start[ij[1]]))
    k = 3 - i - j
    if abs(start[k] - start[i]) < abs(start[k] - start[j]):
        i, j = j, i
    origin = (start[i] + start[j]) / 2
    edge = start[j] - start[i]
    require(abs(edge) > 0, "Degenerate release edge")
    reflect = ((start[k] - origin) / edge).imag < 0

    def align(q):
        result = (q[..., [i, j, k]] - origin) / edge
        return result.conjugate() if reflect else result

    return align, [i + 1, j + 1, k + 1], reflect


def stitch(record, legs):
    """Propagate each release-frame rotation through the complete chain."""
    release = np.array(coords(record["q0"]))
    opposite = np.array(coords(record["q_stop"]))
    align, order, reflected = frame(release)
    paths = []
    q_target, v_target = release, np.zeros(3, dtype=complex)
    rotation = 1 + 0j
    position = velocity = 0.0
    require(len(legs) == 2 * record["m"], "Short leg count")
    for index, (q, a, b) in enumerate(legs):
        node, right = divmod(index, 2)
        # The right launch exchanges bodies 1 and 2 and negates the frame.
        # The next left launch inherits that choice of labels.
        if (node + right) % 2:
            q, a, b = -q[:, [1, 0, 2]], -a[[1, 0, 2]], -b[[1, 0, 2]]
        if not right:
            q, a, b = q[::-1], -b, -a
            rotation = (q_target[1] - q_target[0]) / (q[0, 1] - q[0, 0])
            rotation /= abs(rotation)
        q, a, b = q * rotation, a * rotation, b * rotation
        require(
            np.isfinite(q).all() and np.isfinite(a).all() and np.isfinite(b).all(),
            "Invalid frame",
        )
        pos = float(np.max(abs(q[0] - q_target)))
        vel = float(np.max(abs(a - v_target)))
        require(max(pos, vel) <= 3e-7, "Joint or release mismatch")
        if index == 0:
            begin, brake = pos, vel
        else:
            position = max(position, pos)
            velocity = max(velocity, vel)
        q_target, v_target = q[-1], b
        paths.append(align(q))
    end = float(np.max(abs(q_target - opposite)))
    halt = float(np.max(abs(v_target)))
    require(max(end, halt) <= 3e-7, "Second brake mismatch")
    report = dict(
        order=order,
        reflected=bool(reflected),
        start_gap=begin,
        end_gap=end,
        brake_speed=max(brake, halt),
        joint_position=position,
        joint_velocity=velocity,
    )
    return paths, report


def run_one(raw, check, f):
    row = json.loads(raw)
    require(ID.fullmatch(row["id"]) and row["id"] == check["id"], "Wrong record")
    require(
        check["sha256"] == sha(raw)
        and check["numerical_pass"] is True
        and not check["reasons"],
        "Unchecked input",
    )
    require(
        (check["checks"][1]["factor"], check["checks"][1]["tolerance"]) == (FACTOR, TOLERANCE),
        "Unexpected control profile",
    )
    capture = Capture(f)
    with localcontext() as ctx:
        ctx.prec = 65
        _, stats = compare(row, capture, FACTOR, TOLERANCE)
    require(
        stats["word_equal"] and max(stats["position_gap"], stats["velocity_gap"]) <= 3e-7,
        "Inconsistent control or sampled crossings",
    )
    require(
        max(stats[k] for k in ("energy_drift", "angular_momentum_drift", "centroid_balance"))
        <= 1e-10,
        "Conservation threshold",
    )
    require(
        stats["clearance_sample"] >= 1e-7 and stats["dilation"] <= 2e-6,
        "Clearance or dilatation threshold",
    )
    paths, report = stitch(row, capture.legs)
    report.update(
        id=row["id"],
        sha256=sha(raw),
        steps=stats["steps"],
        clearance=stats["clearance_sample"],
        factor=FACTOR,
        tolerance=TOLERANCE,
        matched_control=(stats == check["checks"][1]),
    )
    return paths, report


def write_cache(path, paths, report):
    body = np.concatenate(paths)
    lengths = np.array(list(map(len, paths)))
    report["array_sha256"] = sha(body.tobytes() + lengths.tobytes())
    with path.open("xb") as stream:
        np.savez(
            stream,
            body=body,
            lengths=lengths,
            report=json.dumps(report, sort_keys=True, allow_nan=False),
        )


def read_cache(path, digest):
    with np.load(path, allow_pickle=False) as obj:
        body, lengths, report = obj["body"], obj["lengths"], json.loads(str(obj["report"]))
    require(
        report["sha256"] == digest
        and report["array_sha256"] == sha(body.tobytes() + lengths.tobytes()),
        "Changed preview cache",
    )
    require(
        lengths.sum() == len(body)
        and min(lengths) >= 2
        and body.shape == (len(body), 3)
        and np.isfinite(body).all(),
        "Malformed preview cache",
    )
    return np.split(body, np.cumsum(lengths)[:-1]), report


def capture_all(data, checks, cache, f):
    cache.mkdir(parents=True, exist_ok=True)
    rows = data.read_bytes().splitlines()
    for i, (raw, s) in enumerate(zip(rows, checks.read_bytes().splitlines(), strict=True)):
        check = json.loads(s)
        path = cache / (sha(raw) + ".npz")
        if path.exists():
            _, report = read_cache(path, sha(raw))
        else:
            parts, report = run_one(raw, check, f)
            write_cache(path, parts, report)
        print(f"{i + 1}/{len(rows)} {report['id']} {report['steps']} steps", flush=True)
        if not report["matched_control"]:
            print(
                f"{report['id']}: accepted mesh differs from stored diagnostics",
                file=sys.stderr,
            )


def compiler(binary):
    target = "-dynamiclib" if sys.platform == "darwin" else "-shared"
    cmd = [
        os.environ.get("CXX", "c++"),
        "-std=c++17",
        "-fPIC",
        "-O3",
        "-fno-fast-math",
        "-ffp-contract=off",
        target,
        str(HERE / "paths.cpp"),
        "-o",
        str(binary),
    ]
    subprocess.run(cmd, check=True)
    f = native(binary)
    thin = C.CDLL(str(binary.resolve())).simplify
    thin.argtypes = [C.c_void_p, C.c_int, C.c_double, C.c_void_p]
    thin.restype = C.c_int
    return f, thin


def vertices(thin, line, tol):
    line = np.ascontiguousarray(line, dtype=np.complex128)
    flags = np.empty(len(line), dtype=np.uint8)
    code = thin(line.ctypes.data, len(line), tol, flags.ctypes.data)
    require(code == 0 and flags[0] and flags[-1], "Simplification failed")
    return np.flatnonzero(flags)


def chord_error(line, retained, decoded):
    # Each source vertex is compared with its corresponding transmitted
    # chord. Distinct times need not be equally spaced along this chord.
    indexes = np.repeat(np.arange(len(retained) - 1), np.diff(retained))
    a = decoded[indexes]
    b = decoded[indexes + 1]
    d = b - a
    norm = d.real * d.real + d.imag * d.imag
    rel = line[:-1] - a
    t = np.divide((rel * d.conjugate()).real, norm, out=np.zeros_like(norm), where=norm != 0)
    return float(max(np.max(abs(rel - np.clip(t, 0.0, 1.0) * d)), abs(line[-1] - decoded[-1])))


def encode(paths, report, tolerance, thin):
    data = np.concatenate(paths)
    bounds = [
        float(data.real.min()),
        float(data.imag.min()),
        float(data.real.max()),
        float(data.imag.max()),
    ]
    x0, y0, x1, y1 = bounds
    size = max(x1 - x0, y1 - y0)
    require(size > 0 and math.isfinite(size), "Invalid drawing bounds")
    origin = complex(x0, y0)
    out = bytearray()
    count = 0
    error = 0.0
    for body in range(3):
        for arc in paths:
            line = arc[:, body]
            retained = vertices(thin, line, tolerance * size)
            points = (line[retained] - origin) * (65535 / size)
            raw = np.rint(np.column_stack((points.real, points.imag)))
            require(raw.min() >= 0 and raw.max() <= 65535, "Drawing out of range")
            out.extend(len(raw).to_bytes(2, "little"))
            out.extend(raw.astype("<u2").tobytes())
            count += len(raw)
            decoded = (raw[:, 0] + 1j * raw[:, 1]) * (size / 65535) + origin
            error = max(error, chord_error(line, retained, decoded) / size)
    require(error < tolerance + 1.1e-5, "Excess sampled path error")
    return dict(
        source=report["sha256"],
        geometry=sha(out),
        bounds=bounds,
        samples=len(data),
        vertices=count,
        max_error=error,
        order=report["order"],
        start_gap=report["start_gap"],
        end_gap=report["end_gap"],
        joint_position=report["joint_position"],
        joint_velocity=report["joint_velocity"],
        brake_speed=report["brake_speed"],
        clearance=report["clearance"],
        data=base64.b64encode(out).decode("ascii"),
    )


def package(data, checks, cache, thin, tolerance, table=None):
    if table is not None:
        with table.open() as f:
            rows = list(csv.DictReader(f))
        reference = {r["id"]: r for r in rows}
        require(len(reference) == len(rows), "Duplicate atlas ID")
    result = {}
    for raw, s in zip(
        data.read_bytes().splitlines(), checks.read_bytes().splitlines(), strict=True
    ):
        row = json.loads(raw)
        key = row["id"]
        audit = json.loads(s)
        require(
            ID.fullmatch(key) and key not in result and key == audit["id"], "Wrong preview ID"
        )
        require(
            sha(raw) == audit["sha256"]
            and audit["numerical_pass"] is True
            and not audit["reasons"],
            "Unconfirmed shooting input",
        )
        paths, report = read_cache(cache / (sha(raw) + ".npz"), sha(raw))
        require(
            all(
                0 <= report[name] <= 3e-7
                for name in (
                    "joint_position",
                    "joint_velocity",
                    "start_gap",
                    "end_gap",
                    "brake_speed",
                )
            ),
            "Invalid cached residuals",
        )
        require(
            report["id"] == key
            and report["factor"] == FACTOR
            and report["tolerance"] == TOLERANCE,
            "Wrong cache profile",
        )
        require(
            len(paths) == 2 * row["m"] and sum(len(p) - 1 for p in paths) == report["steps"],
            "Wrong flight count",
        )
        start = np.array(coords(row["q0"]))
        finish = np.array(coords(row["q_stop"]))
        align, order, _ = frame(start)
        require(order == report["order"], "Label mismatch")
        base = abs(start[order[0] - 1] - start[order[1] - 1])
        require(
            np.max(abs(paths[0][0] - align(start))) * base <= 3e-7
            and np.max(abs(paths[-1][-1] - align(finish))) * base <= 3e-7,
            "Brake mismatch",
        )
        for a, b in zip(paths, paths[1:]):
            require(np.max(abs(a[-1] - b[0])) * base <= 3e-7, "Join mismatch")
        if table is not None:
            r = reference[key]
            require(
                math.isclose(float(r["T_star"]), float(row["Ts"]), rel_tol=1e-7),
                "Period differs from atlas",
            )
            expected = np.array([-0.5, 0.5, complex(float(r["x"]), float(r["y"]))])
            require(np.max(abs(paths[0][0] - expected)) < 1e-6, "Release differs from atlas")
        result[key] = encode(paths, report, tolerance, thin)
    if table is not None:
        require(result.keys() == reference.keys(), "Incomplete preview coverage")
    require(result, "No previews to write")
    return dict(format=1, tolerance=tolerance, orbits=result)


def serialize(content):
    meta = dict(content)
    rows = meta.pop("orbits")

    def encode(x):
        return json.dumps(x, allow_nan=False, separators=(",", ":"))

    body = ",\n".join(encode(k) + ":" + encode(row) for k, row in rows.items())
    return "window.orbitPaths = " + encode(meta)[:-1] + ',"orbits":{\n' + body + "\n}};\n"


def build(args):
    require(0 < args.tolerance <= 0.01, "Invalid relative simplification tolerance")
    require(args.replace or not args.output.exists(), "Output exists. Use --replace to rebuild")
    with tempfile.TemporaryDirectory() as temp:
        cache = args.cache or Path(temp) / "samples"
        f, thin = compiler(Path(temp) / "paths.so")
        capture_all(args.data, args.checks, cache, f)
        content = package(args.data, args.checks, cache, thin, args.tolerance, args.table)
    dist = serialize(content)
    with args.output.open("w" if args.replace else "x") as out:
        out.write(dist)
    print(f"Saved {len(content['orbits'])} previews in {len(dist):,} bytes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=ROOT / "candidates.jsonl")
    parser.add_argument("--checks", type=Path, default=ROOT / "numerical-checks.jsonl")
    parser.add_argument("--table", type=Path, default=ROOT / "orbits.csv")
    parser.add_argument(
        "--cache", type=Path, help="Optional trusted directory of intermediate arrays"
    )
    parser.add_argument("--tolerance", type=float, default=0.0004)
    parser.add_argument(
        "--replace", action="store_true", help="Allow replacing an existing output file"
    )
    parser.add_argument("-o", "--output", type=Path, required=True)
    build(parser.parse_args())
