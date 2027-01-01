"""Finite nonlinear confinement near a simple elliptic S2 satellite."""

import argparse
import hashlib
import json
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
V = HERE.parent
sys.path[:0] = [str(V / "normal_form"), str(V / "return_proof")]
# Local modules are scoped to this executable.
# ruff: noqa: E402
from flight import (
    B,
    P,
    acceleration,
    box,
    configure,
    dyadic,
    frac,
    momentum,
    outward,
    potential,
    recentered,
    require,
    unique,
    velocity,
)
from modes import IDENTITY, IND, RM, J, R, eigen, reduced
from proof import inspect
from prove import parse
from transport import rational

sys.path.insert(0, str(V / "return_events"))
import events

DATA = V.parent / "analysis/paired/data"
ROOT = DATA / "q8-mass.json"
SEED = DATA / "q8-axis/launch.json"
EIGHT = range(8)


def dot(v, w):
    return sum(x * y for x, y in zip(v, w, strict=True))


def launch(z, e, m):
    x, y, p, q = z
    u = (x - frac("1/2")) * p + y * q
    v = (x - frac("1/2")) * q - y * p
    cov = [u, v, -p - u, -q - v]
    vel = velocity(cov, m)
    f = potential(x, y, m)
    disc = f * f - 2 * e * dot(cov, vel)
    require(disc[0] > 0, "collapsed energy branch")
    length = (f + disc.sqrt()) / (2 * e)
    return [
        (-frac("1/2") - x) * length,
        -y * length,
        (frac("1/2") - x) * length,
        -y * length,
    ] + [t / length for t in vel]


def chart(z, m):
    q = z[:4]
    p = momentum(z[4:], m)
    dx, dy = q[2] - q[0], q[3] - q[1]
    a, b = q[0] + q[2], q[1] + q[3]
    u, v = p[0] + p[2], p[1] + p[3]
    d = dx * dx + dy * dy
    require(d[0] > 0, "gauge")
    return [
        -(a * dx + b * dy) / (2 * d),
        (a * dy - b * dx) / (2 * d),
        -dx * u - dy * v,
        dy * u - dx * v,
    ]


def sharp(proof):
    _, raw = parse(proof["output"])
    approx = proof["arithmetic"]
    r = Q(approx["posterior_radius"])
    vals = []
    for name in ("x", "y", "half"):
        mid = raw[name].lo
        vals.append(box([mid - r, mid + r]))
    m = list(map(box, approx["mass_box"]))
    return *vals, m


def record(raw, w):
    header, *rows, tail = raw.splitlines()
    first = header.split()
    require(
        len(first) == 4
        and first[:2] == ["section", "1"]
        and 2 < int(first[2]) < 10000
        and first[3] == str(w)
        and tail == "success",
        "wrong profile",
    )
    fields = {"clearance", "time", "speed", "transverse", "last_duration"} | {
        f"mass{i}" for i in range(3)
    }
    fields.update(f"{key}{i}" for key in ("start", "fixed", "tube") for i in EIGHT)
    fields.update(f"U{i}{j}" for i in EIGHT for j in EIGHT)
    data = {}
    for row in rows:
        key, ball = row.split(" ", 1)
        require(key in fields and key not in data, "bad record")
        mid, r = dyadic(ball)
        data[key] = box([mid - r, mid + r])
    require(set(data) == fields, "missing data")
    return int(first[2]), data


def derivative(proof, data, w, scale):
    X, Y, half, m = sharp(proof)
    for i in range(3):
        require(data[f"mass{i}"].contains(m[i]), "mass coverage")
    e = potential(X, Y, m)
    require(e > 0 and data["clearance"] > 0, "collision or energy")
    delta = B(2) ** (34 - w)
    require(abs(half - data["time"]) < delta and data["time"] > delta, "duration mismatch")
    require(data["transverse"] > 0 and data["last_duration"] > delta, "terminal overlap")
    require(data["speed"] > B(2) ** (-36), "unresolved interior")
    require(2 * B(2) ** (-w) < data["speed"], "velocity gate")
    launchbox = [z + B(0, scale) for z in (X, Y, B(0), B(0))]
    origin = [data[f"start{i}"] for i in EIGHT]
    fixed = [data[f"fixed{i}"] for i in EIGHT]
    tube = [data[f"tube{i}"] for i in EIGHT]
    require(all(t.contains(v) for t, v in zip(tube, fixed, strict=True)), "open tube")
    require(all(component.is_zero() for component in origin[4:]), "invalid reference velocity")
    midpoint = dot(fixed[:4], momentum(fixed[4:], m))
    q, v = tube[:4], tube[4:]
    a, _ = acceleration(q, v, m)
    kinetic2 = dot(v, momentum(v, m))
    require(kinetic2 < 2 * e, "energy branch")
    slope = kinetic2 + dot(q, momentum(a, m))
    require(slope < 0 and abs(midpoint) < -slope * delta, "event bracket")
    field = v + a
    U = RM([[data[f"U{i}{j}"] for j in EIGHT] for i in EIGHT])
    target = chart([P([t]) for t in tube], m)
    require(
        abs(target[0][0] - X) > scale and target[1][0] > 0 and Y > scale,
        "ambiguous second section",
    )
    require((q[0] * q[3] - q[1] * q[2]) > 0, "terminal orientation")
    columns = []
    for j in IND:
        u = launch([P([x, int(i == j)]) for i, x in enumerate(launchbox)], e, m)
        require(
            all(abs(t[0] - origin[k]) < B(2) ** (-w) for k, t in enumerate(u)),
            "launch outside box",
        )
        out = U * RM([[t[1]] for t in u])
        tangent = [out[k, 0] for k in EIGHT]
        grad = dot(tangent[:4], momentum(v, m)) + dot(q, momentum(tangent[4:], m))
        arr = [P([tube[i], tangent[i] - field[i] * grad / slope]) for i in EIGHT]
        columns.append([t[1] for t in chart(arr, m)])
    A = RM(columns).transpose()
    require((A.transpose() * J * A).overlaps(J), "incompatible with symplecticity")
    return A


def mid(A):
    return RM([[A[i, j].mid() for j in IND] for i in IND])


def norm(A):
    return sum(A[i, j].abs_upper() ** 2 for i in IND for j in IND).sqrt()


def short(x):
    return frac((rational(x.mid()) * 2**96 // 1) * Q(1, 2**96))


def dyadic_matrix(A):
    return RM([[short(A[i, j]) for j in IND] for i in IND])


def axes(proof):
    A = reduced(proof)
    z = list(map(box, proof["arithmetic"]["spectrum"]["reciprocal_indices"]))
    V, lam, _ = eigen(A, z)
    S = mid(
        RM(
            [
                [(V[i, j // 2 * 2].real if j % 2 == 0 else V[i, j // 2 * 2].imag) for j in IND]
                for i in IND
            ]
        )
    )
    require(not S.det().contains(0), "singular")
    S = RM([[S[i, j] * (B(2) ** -6 if j > 1 else B(1)) for j in IND] for i in IND])
    S = dyadic_matrix(S)
    rotation = RM(4, 4)
    for j in (0, 2):
        c = short(lam[j].real)
        s = (1 - c * c).sqrt()
        rotation[j, j] = c
        rotation[j, j + 1] = s
        rotation[j + 1, j] = -s
        rotation[j + 1, j + 1] = c
    return S, rotation


WORD = "32121212121212123"
CENTER = [
    "0.11820553833745293767407663254287261012840249313994020883093",
    "0.20900331307400660333003276344680867345472679001923968582284",
]
WIDTH = 170
JUMP = Q(142, 10**14)
LIMIT = 10**7
FRACTIONS = [((422226, 1111967), (371789, 979137)), ((101621, 705452), (272989, 1895087))]
RAW = HERE / "flow.txt"
RESULT = HERE / "result.json"


def window(c, margin, pairs):
    t = c.acos() / (2 * B.pi())
    (a, b), (u, v) = pairs
    require(min(b, v) > 0 and u * b - a * v == 1, "not Farey neighbours")
    require(frac(Q(a, b) + margin) < t < frac(Q(u, v) - margin), "angle outside certified gap")
    return dict(centre_turns=outward(t, 10**24), left=[a, b], right=[u, v], through=b + v - 1)


def angle_test(rotation):
    # Every chord with length <= j*JUMP, j<=LIMIT, lies over a short arc.
    # First use 4 d <= chord, then sin(y) >= y(1-y^2/6).
    y = B.pi() * frac(JUMP * LIMIT / 4)
    require(2 * B.pi() * (1 - y * y / 6) > frac(Q("6.28")), "chord correction")
    return [window(rotation[2 * i, 2 * i], JUMP / Q("6.28"), FRACTIONS[i]) for i in range(2)]


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def theorem(proof, raw):
    steps, data = record(raw, WIDTH)
    require(proof["parameters"][-1] == 310 and proof["profile"] == "deep", "mass cube")
    ev = events.check(proof["event_log"], proof)
    require(
        ev["word"] == WORD * 8 and ev["least_marked_period"] == 8, "unrecognized base orbit"
    )
    # The computations below use the full nonlinear lift and event correction.
    A = derivative(proof, data, WIDTH, B(2) ** -173)
    S, rotation = axes(proof)
    for i in IND:
        for j in IND:
            if (i < 2) != (j % 2 == 0):
                require(S[i, j].is_zero(), "basis violates reversal")
    C = dyadic_matrix((mid(A) * R * S).inv())
    require(not C.det().contains(0), "singular preconditioner")
    require(norm(S) < 4 and norm(S.inv()) < 3900, "bad chart conditioning")
    a = norm(IDENTITY - C * A * R * S)
    b = norm(C * R * A * S - rotation)
    require(a < 1 and (a + b) / (1 - a) < frac(JUMP), "nonlinear bound inconclusive")
    tests = angle_test(rotation)
    through = min(LIMIT, *(t["through"] for t in tests))
    X, Y, h, m = recentered(proof)
    for t, c in zip([X, Y], CENTER, strict=True):
        require(abs(t - frac(c)) < B(2) ** -195, "centre unresolved")
    # Embedded square in the two shape and two momentum variables.
    require(2 * 3900 * (Q(2) ** -190 + Q(2) ** -195) < Q(2) ** -176, "embedded cube")
    horizon = 10**11
    require(horizon * JUMP < Q(1, 7) and through < horizon, "iteration budget")
    e = potential(X, Y, m)
    t = 2 * (data["time"] + B(0, B(2) ** (34 - WIDTH))) * e * e.sqrt()
    clock_error = 2 * horizon * (abs(h - data["time"]) + B(2) ** (34 - WIDTH)) * e * e.sqrt()
    require(clock_error < frac("8e-30"), "accumulated clock error")
    clearance = data["clearance"] * e
    require(
        clearance > frac("0.0089") and frac("89.11411") < t < frac("89.11412"), "physical units"
    )
    require(through * Q("89.11411") > 186000000, "exclusion duration")
    brake_hits = through // 2
    require(2 * brake_hits * Q("89.11412") < through * Q("89.11411"), "brake timing separation")
    # An exact release with a unit base. At rest the shape fixes the
    # energy-normalized orbit independently of the initial length choice.
    sample_x = Q(CENTER[0]) + Q(2) ** -190
    require(frac(sample_x) > X, "test launch overlaps the base orbit")
    return dict(
        example_rest_launch=dict(unit_edge_x=str(sample_x), unit_edge_y=CENTER[1]),
        no_second_brake_through_full_hits=brake_hits,
        syzygies_before_next_possible_brake=brake_hits * len(ev["word"]),
        format="trisolaris.nonlinear-return.v1",
        source_sha256=digest(ROOT),
        input_sha256=digest(SEED),
        flow_sha256=hashlib.sha256(raw.encode()).hexdigest(),
        steps=steps,
        launch_width_bits=WIDTH,
        centre=CENTER,
        chart_cube_bits=190,
        mode_radius_bits=176,
        basis=[[str(rational(S[i, j])) for j in IND] for i in IND],
        rotation_cosines=[str(rational(rotation[i, i])) for i in (0, 2)],
        residual_norms=[outward(x, 10**24) for x in (a, b)],
        scale=10**24,
        step_error_bound=str(JUMP),
        turns_and_gaps=tests,
        excluded_counts_through=through,
        excluded_normalized_time=186000000,
        total_clock_error_upper="8e-30",
        tracked_returns_each_direction=horizon,
        syzygies_each_direction=horizon * len(ev["word"]),
        word_per_return=ev["word"],
        duration=outward(t, 10**24),
        clearance_lower=outward(clearance, 10**24)[0],
    )


def read(p):
    return json.loads(p.read_bytes(), object_pairs_hook=unique)


def fresh():
    values = read(SEED)
    args = [values["x"], values["y"], values["T"], *values["masses"], str(WIDTH)]
    p = subprocess.run([HERE / "build/flight", *args], capture_output=True, text=True)
    require(p.returncode == 0 and not p.stderr, p.stderr[-300:] or "integration failed")
    return p.stdout


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--integrate", action="store_true", help="repeat the neighbourhood flight")
    opt = cli.parse_args()
    configure()
    proof = inspect(SEED, read(ROOT))
    stored = theorem(proof, RAW.read_text())
    require(stored == read(RESULT), "saved result differs")
    if opt.integrate:
        new = theorem(proof, fresh())
        require(
            new["basis"] == stored["basis"]
            and new["rotation_cosines"] == stored["rotation_cosines"],
            "different model",
        )
        print("Recomputed the neighbourhood flight. Stored central orbit assumed.")
    else:
        print("Stored central orbit and neighbourhood flight assumed.")
    print("Tracked returns in each direction", stored["tracked_returns_each_direction"])
    print("Excluded exact repetitions off centre through", stored["excluded_counts_through"])


if __name__ == "__main__":
    main()
