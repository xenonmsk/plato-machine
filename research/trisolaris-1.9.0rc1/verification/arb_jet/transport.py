"""Enclose fixed-time cubic Euler-chart responses along 20 polarization rays."""

import argparse
import gzip
import hashlib
import json
import math
import subprocess
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path

from flint import arb as B
from flint import arb_series as P
from flint import ctx

HERE = Path(__file__).resolve().parent
NATIVE = HERE / "build" / "transport"
RAYS = list(combinations_with_replacement(range(4), 3))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rational(x):
    m, e = x.man_exp()
    return Q(int(m)) * Q(2) ** int(e)


def outward(x, scale):
    require(x.is_finite(), "nonfinite interval")
    return [math.floor(rational(x.lower()) * scale), math.ceil(rational(x.upper()) * scale)]


def dyadic(s):
    m, e, r, f = [int(i, 16) for i in s.split()]
    require(
        (m or not e) and (r or not f) and max(abs(e), abs(f)) <= 32768 and r >= 0,
        "bad native endpoint",
    )
    return Q(m) * Q(2) ** e, Q(r) * Q(2) ** f


def ray(i, j, k):
    return [int(t in (i, j, k)) * (-1 if i < j == k == t else 1) for t in range(4)]


def prepare(seed, indices):
    # The dispersion parameter multiplies the direction divided by 256.
    scale = seed["scale"]

    def box(name):
        lo, hi = seed[name]
        require(
            type(lo) is int and type(hi) is int and 0 < lo <= hi < 10**450, "invalid " + name
        )
        return (B(lo) / scale).union(B(hi) / scale)

    require(type(scale) is int and 1 <= scale < 10**450, "invalid scale")
    x, y = box("vx"), box("vy")
    end = box("T") / 4
    values = (-1, 1, x, y)
    energy = 3 * (x * x + y * y) - B(5) / 2
    require(energy < 0, "expected negative energy")
    a, b, u, v = [P([B(z), B(d) / 256], 4) for z, d in zip(values, ray(*indices), strict=True)]
    w = -(2 * a + b) * v / (a + 2 * b)
    U = 1 / (b - a) - 1 / (2 * a + b) + 1 / (a + 2 * b)
    disc = 4 * (U + energy) - 3 * u * u - 4 * (v * v + w * w + v * w)
    require(disc[0] > 0, "velocity branch not isolated")
    vx2 = (disc.sqrt() - u) / 2
    rows = [[t[n] for t in (a, P([]), b, P([]), u, v, vx2, w)] for n in range(4)]
    # The chosen square root at the Euler base is 3*vx for vx > 0.
    rows[0][6:] = [x, y]
    return end, rows


def forward(seed, indices, profile, scale, trace=None):
    old = ctx.prec, ctx.cap
    try:
        return _forward(seed, indices, profile, scale, trace)
    finally:
        ctx.prec, ctx.cap = old


def _forward(seed, indices, profile, scale, trace):
    require(tuple(indices) in RAYS, "unknown ray")
    bits, degree, factor = profile
    ctx.prec = max(512, bits + 64)
    ctx.cap = 4
    end, rows = prepare(seed, indices)
    unit = 1 << ctx.prec
    fields = [bits, degree, factor, unit, *outward(end, unit)]
    for values in rows:
        for x in values:
            fields.extend(outward(x, unit))
    raw = " ".join(map(str, fields)) + "\n"
    proc = subprocess.run(
        [NATIVE] + (["--trace"] if trace is not None else []),
        input=raw,
        text=True,
        capture_output=True,
    )
    require(proc.returncode == 0, proc.stderr[-256:].strip() or "native worker failed")
    steps, lower, *items = proc.stdout.splitlines()
    require(len(items) == 32 and int(steps) > 0, "malformed response")
    lo, rad = dyadic(lower)
    require(lo > rad, "unresolved collision bound")

    def bounds(s):
        a, b = dyadic(s)
        return [math.floor((a - b) * scale), math.ceil((a + b) * scale)]

    extra = {}
    if trace is not None:
        require(len(proc.stderr.splitlines()) == int(steps) * 97, "incomplete trace")
        name = "".join(map(str, indices)) + ".txt.gz"
        body = (raw + proc.stderr + proc.stdout).encode()
        with (trace / name).open("xb") as f:
            f.write(gzip.compress(body, compresslevel=3, mtime=0))
        extra.update(trace=name, uncompressed_sha256=hashlib.sha256(body).hexdigest())
    return dict(
        **extra,
        direction=ray(*indices),
        indices=list(indices),
        steps=int(steps),
        minimum_distance_lower=str(lo - rad),
        coefficients=[[bounds(x) for x in items[n * 8 : n * 8 + 8]] for n in range(4)],
        request_sha256=hashlib.sha256(raw.encode()).hexdigest(),
        response_sha256=hashlib.sha256(proc.stdout.encode()).hexdigest(),
    )


def job(task):
    return forward(*task)


def compute(seed, profile, scale, workers, trace=None):
    from concurrent.futures import ProcessPoolExecutor

    require(1 <= workers <= 16, "worker count out of range")
    require(type(scale) is int and 1 <= scale < 10**401, "invalid output scale")
    inputs = [(seed, k, profile, scale, trace) for k in RAYS]
    if workers == 1:
        data = list(map(job, inputs))
    else:
        with ProcessPoolExecutor(workers) as pool:
            data = list(pool.map(job, inputs))
    return dict(
        format="trisolaris.fixed-jet.v1",
        seed=seed,
        scale=scale,
        convention="q1x q1y q2x q2y v1x v1y v2x v2y, directional Taylor coefficients, input divided by 256",
        profile=profile,
        results=data,
        native_sha256=hashlib.sha256(NATIVE.read_bytes()).hexdigest(),
        credit="Plato machine (by Konstantin Maltsev). AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2.",
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("-o", "--output", type=Path, required=True)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument(
        "--trace",
        type=Path,
        help="New directory for compressed Picard tubes and remainder terms",
    )
    p.add_argument(
        "--repeat", action="store_true", help="Use a different time mesh and higher precision"
    )
    opt = p.parse_args()
    require(not opt.output.exists(), "use a new output path")

    def unique(v):
        require(len(dict(v)) == len(v), "repeated key")
        return dict(v)

    seed = json.loads(opt.input.read_bytes(), object_pairs_hook=unique)
    require(set(seed) == {"vx", "vy", "T", "scale"}, "unexpected Euler seed fields")
    profile = (426, 94, 0.043) if opt.repeat else (380, 88, 0.048)
    if opt.trace:
        opt.trace.mkdir()
    report = compute(seed, profile, 10**70, opt.workers, opt.trace)
    with opt.output.open("x") as f:
        print(json.dumps(report, indent=2, allow_nan=False), file=f)


if __name__ == "__main__":
    main()
