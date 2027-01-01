"""Blind S2 forecasts from a reflected half return. No child trajectory is read."""

import argparse
import hashlib
import json
import math
import sys
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
NF = BASE / "verification/normal_form"
sys.path.insert(0, str(NF))
from flight import (
    B,
    load,
    box,
    unique,
    recentered,
    configure,
    half_map,
    potential,
    outward,
    require,
)
from modes import CM, PAIRS, IND, RM, R, reduced, eigen, substitute
from panel import identify, EXAMPLES
from prove import parse
from certify import assess

ROOT = NF / "roots/S2.json"
FILES = [
    ROOT,
    NF / "result.json",
    NF / "flights.json",
    EXAMPLES / "proofs/S2.json",
    EXAMPLES / "inputs/S2.json",
]
MASS = ["1", "0.7886", "0.4065"]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def coefficients():
    configure()
    proof = load(ROOT)
    old = load(EXAMPLES / "proofs/S2.json")
    identify(old, proof)
    data = recentered(proof)
    X, Y, t, m = data
    e = potential(X, Y, m)
    result = json.loads(FILES[1].read_bytes(), object_pairs_hook=unique)
    records = json.loads(FILES[2].read_bytes(), object_pairs_hook=unique)
    require(result == assess(proof, records), "inconsistent archived normal form")
    H = half_map(data, records["centered"])
    A = reduced(proof)
    z = list(map(box, proof["arithmetic"]["spectrum"]["reciprocal_indices"]))
    V, lam, sig = eigen(A, z)
    require(all(s < 0 for s in sig), "signed actions")
    _, raw = parse(proof["output"])

    def get(s):
        v = raw[s]
        return box((v.lo, v.hi))

    a, b, c, d = [get(k) for k in ("rx", "ry", "sx", "sy")]
    u, v = c - a, d - b
    l = (u * u + v * v).sqrt()
    rx = -(u * (a + c) + v * (b + d)) / (2 * l * l)
    ry = (u * (b + d) - v * (a + c)) / (2 * l * l)
    rt = t / (l * l.sqrt())
    wider = old["arithmetic"]["root_box"]
    for key, w in zip(("x", "y", "half"), (rx, ry, rt), strict=True):
        from flight import frac

        lo, hi = map(frac, wider[key])
        require(lo < w < hi, "reflected root not identified")
    S = RM([[int(i == j) * (-1 if i % 2 else 1) for j in IND] for i in IND])
    M = S * A
    trace = sum(M[k, k] for k in IND)
    signs = [
        s
        for s in product((1, -1), repeat=2)
        if trace.overlaps(sum(a * (2 + b).sqrt() for a, b in zip(s, z, strict=True)))
    ]
    require(signs == [(-1, 1)], "ambiguous half lift")
    freq = [
        (z[i] / 2).acos() / (4 * B.pi()) + (B(1) / 2 if signs[0][i] < 0 else B(0))
        for i in (0, 1)
    ]
    for j in (0, 2):
        angle = 2 * B.pi() * freq[j // 2]
        from flint import acb

        mu = acb(angle.cos(), angle.sin())
        require(
            (mu**2).overlaps(lam[j])
            and all(
                (sum(M[k, p] * V[p, j] for p in IND) - V[k, j] * mu).contains(0) for k in IND
            ),
            "half multiplier incoherent",
        )
    tau = RM([[box(ab) / (2 * result["scale"]) for ab in row] for row in result["twist"]])
    # The unique quadratic coordinate change is shared by the half map and its square.
    inv = (CM(A * R) * V).inv()
    W = [{(j,): V[i, j] for j in IND} for i in IND]
    Y2 = substitute(H, W)
    B2 = substitute(H, [{(j,): R[i, i] * V[i, j] * lam[j] for j in IND} for i in IND])
    for i, j in PAIRS:
        g = inv * CM([[R[k, k] * Y2[k][i, j] - B2[k][i, j]] for k in IND])
        w = V * CM([[g[k, 0] / (lam[i] * lam[j] - lam[k])] for k in IND])
        for k in IND:
            W[k][i, j] = w[k, 0]
    scale = [(-2 * s).sqrt() / 256 for s in sig]
    proj = RM([[2 * V[i, 2 * j].real / (256 * scale[j]) for j in range(2)] for i in range(2)])
    return dict(
        X=X, Y=Y, t=t, e=e, m=m, freq=freq, tau=tau, W=W, scale=scale, proj=proj, trace=trace
    )


def project(c, z, order=2):
    values = [z[i // 2] / c["scale"][i // 2] for i in IND]
    result = []
    for j in IND:
        value = (
            sum(
                a * math.prod(values[k] for k in m)
                for m, a in c["W"][j].items()
                if len(m) <= order
            )
            / 256
        )
        require(value.imag.contains(0), "nonreal")
        if j > 1:
            require(value.real.contains(0), "not reversible")
        else:
            result.append([c["X"], c["Y"]][j] + value.real)
    return result


def model(c, q, k):
    require(q >= 2 and not q % 2 and math.gcd(q, *k) == 1, "nonprimitive even mark")
    f = [2 * B.pi() * (B(p) / q - z) for p, z in zip(k, c["freq"], strict=True)]
    action = c["tau"].inv() * RM([[v] for v in f])
    if not all(action[i, 0] > 0 for i in (0, 1)):
        return
    mark = sum(action[i, 0] * f[i] for i in (0, 1))
    delta = -mark * c["e"].sqrt() / 4
    if delta.contains(0):
        return
    modes = [action[i, 0].sqrt() for i in (0, 1)]
    return delta, modes


def seeds(c, q, k):
    shift, amplitudes = model(c, q, k)
    out = []
    for a, b in product((1, -1), repeat=2):
        z = [a * amplitudes[0], b * amplitudes[1]]
        for order in (1, 2):
            x, y = project(c, z, order)
            energy = potential(x, y, c["m"])
            period = q * (c["t"] * c["e"] * c["e"].sqrt() + shift) / (energy * energy.sqrt())
            out.append((a, b, order, x, y, period))
    return out


CANDIDATES = (14, 22, 26, 38, 8, 10, 16, 20, 24, 28, 32, 34, 40, 6, 12, 4, 2, 54, 78)


def bands(c):
    T = c["tau"]
    for label, i, j in (("positive", 50, 100), ("negative", 54, 100)):
        r = (B(i) / j) ** 2
        gap = -(T[0, 0] + 2 * T[0, 1] * r + T[1, 1] * r**2) * c["e"].sqrt() / 4
        require(gap > 0 if label == "positive" else gap < 0, "unsafe cone")
        yield label, dict(boundary=[i, j], coefficient=outward(gap, 10**9), scale=10**9)


def record(c, q, k):
    d, z = model(c, q, k)
    data = [
        dict(s=[a, b], degree=o, x=str(float(x)), y=str(float(y)), T=str(float(t)))
        for a, b, o, x, y, t in seeds(c, q, k)
    ]
    return dict(
        k=list(k),
        model_shift=outward(d, 10**24),
        scale=10**24,
        amplitudes=[outward(u, 10**16) for u in z],
        amplitude_scale=10**16,
        seeds=data,
    )


def forecast():
    c = coefficients()
    items = []
    for q in CANDIDATES:
        trials = {"positive": [], "negative": []}
        for i in range(max(1, int(q * 0.673) - 2), int(q * 0.673) + 3):
            for j in range(max(1, int(q * 0.077)), int(q * 0.077) + 4):
                k = i, j
                if math.gcd(q, *k) != 1:
                    continue
                result = model(c, q, k)
                if result is None:
                    continue
                d, z = result
                if z[1] * 100 < z[0] * 50 and d > 0:
                    label = "positive"
                elif z[1] * 100 > z[0] * 54 and d < 0:
                    label = "negative"
                else:
                    continue
                trials[label].append((max(map(float, z)), k))
        if all(trials.values()):
            items.append(dict(q=q, **{s: record(c, q, min(v)[1]) for s, v in trials.items()}))
    return dict(
        format="s2.forecast.v1",
        source={str(p.relative_to(BASE)): sha(p) for p in FILES},
        masses=MASS,
        G=1,
        energy=-1,
        trace=outward(c["trace"], 10**20),
        trace_scale=10**20,
        frequencies=[outward(v, 10**20) for v in c["freq"]],
        frequency_scale=10**20,
        modal_matrix=[[outward(c["proj"].inv()[i, j], 10**16) for j in (0, 1)] for i in (0, 1)],
        matrix_scale=10**16,
        cells=dict(bands(c)),
        table=items,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", "--output", type=Path, required=True)
    res = forecast()
    with parser.parse_args().output.open("x") as f:
        print(json.dumps(res, indent=2), file=f)
