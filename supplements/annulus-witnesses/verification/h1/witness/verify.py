"""Recheck the H1 comparison witnesses in relative Cartesian coordinates."""

import argparse
import hashlib
import json
import subprocess
from fractions import Fraction as Q
from pathlib import Path

from flint import arb as B
from flint import arb_mat as Mat
from flint import ctx

HERE = Path(__file__).resolve().parent
SCALE = 10**30
CASES = {
    "eight": ("-1", "0.347116888118926", "0.532724945388037", "0.527159498577189", 45),
    "fourteen": (
        "-1.815592806844632",
        "-0.62516013346438118994280869885882257662",
        "0.166518933575563919534374016328945445268",
        "4.99680804275260499653768867566681376854",
        84,
    ),
}
SOURCE = "9a8c6a2e743b0ecabbf5e8dbd63d7296fb9233b861ed33bbab32c835951fbc7b"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def dyadic(x):
    m, e = x.man_exp()
    return int(m) * Q(2) ** int(e)


def bounds(x):
    return dyadic(x.lower()), dyadic(x.upper())


def outward(x):
    lo, hi = bounds(x)
    return [lo * SCALE // 1, -(-hi * SCALE // 1)]


def ceil(x):
    return -(-x * SCALE // 1)


def balls(parts, n):
    require(len(parts) == 4 * n, "wrong field length")
    result = []
    for j in range(0, len(parts), 4):
        m, k, r, d = (int(x, 16) for x in parts[j : j + 4])
        require(r >= 0 and max(abs(k), abs(d)) < 10000, "bad dyadic")
        result.append(B((m, k), (r, d)))
    return result


def decode(raw):
    head, *body, last = raw.splitlines()
    require(last == "end_of_record", "incomplete record")
    mesh, n, k = head.split()
    require(mesh == "mesh" and 1 < int(n) < 20000 and 0 <= int(k) < 20000, "invalid mesh")
    order = dict(launch=8, centre=8, end=8, field=8, bounds=5, angles=3)
    order.update({f"column{j}": 8 for j in range(8)})
    require(len(body) > len(order), "missing fields")
    z = {}
    for line, (name, size) in zip(body[: len(order)], order.items(), strict=True):
        key, *data = line.split()
        require(key == name, "unexpected field")
        z[key] = balls(data, size)
    events = []
    for line in body[len(order) :]:
        t, label, *data = line.split()
        require(t == "event" and label in ("1", "2", "3"), "unexpected event")
        lo, hi, rate = balls(data, 3)
        require(lo.is_exact() and hi.is_exact() and dyadic(lo) <= dyadic(hi), "bad clock")
        events.append((int(label), lo.union(hi), rate))
    return int(n), int(k), z, events


def launch(name, parameters):
    a0, b0, c0, t0, w = parameters
    a = B(a0)
    b, c, h = (B(s) + B(0, B(2) ** -w) for s in (b0, c0, t0))
    if name == "eight":
        z = [-2, 0, -1, 0, 0, 0, -3 * b, -3 * c]
        columns = [[0] * 6 + [-3, 0], [0] * 7 + [-3]]
    else:
        require(a < b < -a - b, "wrong initial order")
        z = [2 * a + b, 0, a + 2 * b, 0, 0, 3 * b * c, 0, -3 * a * c]
        columns = [[1, 0, 2, 0, 0, 3 * c, 0, 0], [0, 0, 0, 0, 0, 3 * b, 0, -3 * a]]
    return z, Mat(columns).transpose(), h


def triangle(z):
    x, y, u, v = z[:4]
    return x * v - y * u


def energy(z):
    x, y, u, v, p, q, w, s = z
    potential = sum(
        1 / (B(a) ** 2 + B(b) ** 2).sqrt() for a, b in ((x, y), (u, v), (x - u, y - v))
    )
    kinetic = sum(B(a) ** 2 + B(b) ** 2 for a, b in ((p, q), (w, s), (p - w, q - s))) / 6
    return potential - kinetic


def vectors(name, z):
    x, y, u, v = z[:4]
    if name == "eight":
        return [-(x + u) / 3, -(y + v) / 3], [x - u, y - v]
    return [(2 * u - x) / 3, (2 * v - y) / 3], [x, y]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def residual(name, z, tangent=None):
    a, b = vectors(name, z)
    u, v = vectors(name, z[4:])
    if tangent is None:
        return [dot(a, b), dot(a, u), dot(b, v)]
    da, db = vectors(name, tangent)
    du, dv = vectors(name, tangent[4:])
    return [dot(a, db) + dot(da, b), dot(a, du) + dot(da, u), dot(b, dv) + dot(db, v)]


def norm(A):
    return max(
        dyadic(sum(abs(A[i, j]) for j in range(A.ncols())).upper()) for i in range(A.nrows())
    )


def inclusion(name, data, parameters):
    z, L, T = launch(name, parameters)
    require(all(a.overlaps(b) for a, b in zip(data["launch"], z, strict=True)), "start")
    require(
        all(a.contains(b) for a, b in zip(data["end"], data["centre"], strict=True)),
        "terminal inclusion",
    )
    require(
        all(x.overlaps(y) for x, y in zip(data["field"][:4], data["end"][4:], strict=True)),
        "terminal velocities",
    )
    require(abs(triangle(data["end"])) > 0, "collinear terminal")
    U = Mat([data[f"column{j}"] for j in range(8)]).transpose()
    omega = Mat(
        [
            [
                0
                if (i < 4) == (j < 4) or i % 2 != j % 2
                else (1 if i < 4 else -1) * (2 if i % 4 == j % 4 else -1)
                for j in range(8)
            ]
            for i in range(8)
        ]
    )
    require((U.transpose() * omega * U).overlaps(omega), "symplectic pairing")
    Y = U * L
    columns = [[Y[i, j] for i in range(8)] for j in range(2)] + [data["field"]]
    J = Mat([residual(name, data["end"], v) for v in columns]).transpose()
    C = Mat([[J[i, j].mid() for j in range(3)] for i in range(3)]).inv()
    require(abs(C.det()) > 0, "preconditioner")
    eye = Mat([[int(i == j) for j in range(3)] for i in range(3)])
    F = Mat([[entry] for entry in residual(name, data["centre"])])
    defect, q = norm(C * F), norm(eye - C * J)
    r = Q(2) ** -parameters[-1]
    require(q + defect / r < 1, "shooting inclusion failed")
    return T, defect, q


def pattern(word):
    n = len(word)
    return dict(
        ii=[i for i in range(n) if word[i] == word[(i + 1) % n]],
        iji=[i for i in range(n) if word[i] == word[(i + 2) % n] != word[(i + 1) % n]],
    )


def cyclic_reduce(word):
    stack = ""
    for x in word:
        stack = stack[:-1] if stack.endswith(x) else stack + x
    while len(stack) > 1 and stack[0] == stack[-1]:
        stack = stack[1:-1]
    return stack


def expand(name, events, T, H):
    """Build the half-open marked period, with signs and physical clocks."""
    start = 1 if name == "eight" else -1
    raw = "".join(str(x) for x, t, s in events)
    require(raw == ("2" if name == "eight" else "2123"), "quarter word")
    require(events[0][1].is_zero(), "launch time")
    for j, (label, t, rate) in enumerate(events):
        require((start * (-1) ** j) * rate > 0 and t < T, "event orientation")
        if j:
            require(events[j - 1][1] < t, "ambiguous event order")
    block = list(events)
    if name == "eight":
        perm = {1: 3, 2: 1, 3: 2}
        order = 6
    else:
        perm = {1: 3, 2: 2, 3: 1}
        block.extend((perm[i], 2 * T - t, -r) for i, t, r in events[:0:-1])
        order = 2
    factor = H * H.sqrt()
    full = []
    for j in range(order):
        full.extend((i, t + 2 * j * T, r) for i, t, r in block)
        block = [(perm[i], t, -r) for i, t, r in block]
    word = "".join(str(x) for x, t, r in full)
    require(word == ("213213" if name == "eight" else "21231232321321"), "physical order")
    period = 2 * order * T
    table = []
    for j, (label, t, rate) in enumerate(full):
        require(t < period and (j == 0 or full[j - 1][1] < t), "ordered cycle")
        require((-1) ** j * start * rate > 0, "full orientation")
        table.append(
            dict(
                middle=label,
                time_minus_one=outward(t * factor),
                area_rate_minus_one=outward(rate * H.sqrt()),
            )
        )
    signed = [(i, start * (-1) ** j) for j, (i, t, r) in enumerate(full)]
    require(
        not any(signed[j:] + signed[:j] == signed for j in range(1, len(word))),
        "shorter signed cycle",
    )
    require(cyclic_reduce(word) == word, "not cyclically reduced")
    if name == "eight":
        require(word == "213" * 2, "eight class")
    else:
        require(len(word) % 6 != 0 and pattern(word)["iji"], "topology")
    return period * factor, word, table


def rotation_obstruction(theta):
    # Consecutive neighbours of the entire measured interval, verified
    # directly by cross multiplication. No claim about irrationality.
    lo, hi = bounds(-theta / (2 * B.pi()))
    require(0 < lo <= hi < 1, "nontrivial phase")
    a, b, c, d = 0, 1, 1, 1
    for _ in range(1000):
        m = Q(a + c, b + d)
        if m < lo:
            a, b = m.numerator, m.denominator
        elif m > hi:
            c, d = m.numerator, m.denominator
        else:
            break
    require(b * c - a * d == 1 and Q(a, b) < lo <= hi < Q(c, d), "Farey bracket")
    return dict(
        absolute_principal_turns=[str(lo), str(hi)],
        strict_farey_bracket=[str(Q(a, b)), str(Q(c, d))],
        minimum_inertial_multiple=b + d,
    )


def phase(name, endpoint, turns):
    a, _ = vectors(name, endpoint)
    x, y = a
    require(abs(x) > 0 and abs(y) > 0, "axis uncertainty")
    phi = B.atan2(y, x)
    if name == "eight":
        theta = B(0)
        lifts = [B(0)] * 3
        winding = [0, 0, 0]
    else:
        theta = 4 * phi
        tau = 2 * B.pi()
        require(-B.pi() < theta < 0, "nonidentity rotation")
        a, b, c = turns
        lifts = [2 * (a + c), 4 * b, 2 * (a + c)]
        for t in lifts:
            # Symmetry fixes the residue modulo 2*pi. The positive lift chooses it.
            require(B.pi() < t < tau and (t - theta - tau).contains(0), "rotation lift")
        winding = [1, 1, 1]
    return dict(
        terminal_axis_radians=outward(phi),
        rotation_principal=outward(theta),
        edge_lifts_first_arc=[outward(t) for t in turns],
        edge_lifts_full=[outward(t) for t in lifts],
        winding_relative_to_principal=winding,
        return_obstruction=rotation_obstruction(theta) if name == "fourteen" else None,
    )


def section(name, parameters, H):
    """Normalize the launch only. An outside launch has no H1 cell."""
    a, b, c, _ = map(B, parameters[:4])
    rad = B(2) ** -parameters[4]
    b, c = b + B(0, rad), c + B(0, rad)
    if name == "eight":
        ratio = B("1/2")
        d = 2 * H
        beta = b * (6 / H).sqrt()
        mu = c * (6 / H).sqrt()
        reflection = False
    else:
        g = -a - b
        ratio = (b - a) / (g - a)
        d = (g - a) * H
        beta = B(0)
        mu = c * (3 * (a * a + b * b + g * g) / H).sqrt()
        reflection = True
    potential = (1 + 1 / (ratio * (1 - ratio))) / d
    require(mu > 0 and (beta**2 + mu**2).overlaps(2 * (potential - 1)), "section energy")
    if name == "eight":
        require(
            B("20/11") < potential < B("20/9") and d < 5 and mu**2 > B("1/18"), "section limits"
        )
    else:
        require(potential < B("20/11"), "outside control")
    return dict(
        lambda_interval=outward(ratio),
        U=outward(potential),
        diameter=outward(d),
        alpha=outward(B(0)),
        beta=outward(beta),
        mu=outward(mu),
        reflected_y=reflection,
        launch_in_H1_section=(name == "eight"),
    )


def audit(name, raw):
    params = CASES[name]
    source_radius = Q(10) ** (-11 if name == "eight" else -20)
    require(Q(2) ** -params[-1] < Q((source_radius * 2**240) // 1, 2**240), "source nesting")
    steps, cuts, data, events = decode(raw)
    T, defect, q = inclusion(name, data, params)
    H, clearance, guard, lo, hi = data["bounds"]
    require(H > 0 and min(clearance.lower(), guard.lower()) > 0, "distance or angle")
    require(H.overlaps(energy(data["launch"])) and H.overlaps(energy(data["end"])), "energy")
    left, right = bounds(lo)[0], bounds(hi)[1]
    limits = (
        (Q(".030230959759"), Q(".030230959760"))
        if name == "eight"
        else (Q(".500190202320476068"), Q(".500190202320476069"))
    )
    require(limits[0] < left <= right < limits[1], "thickness")
    period, word, table = expand(name, events, T, H)
    return dict(
        case=name,
        status="certified_existence",
        normalization="E=-1, G=1, equal unit masses, J=0",
        source_sha256=SOURCE,
        worker_output_sha256=hashlib.sha256(raw.encode()).hexdigest(),
        section=section(name, params, H),
        inputs=list(params[:4]),
        radius_bits=params[-1],
        steps=steps,
        cuts=cuts,
        scale=SCALE,
        shot_offset_upper=ceil(defect),
        contraction_upper=ceil(q),
        posterior_radius=str(defect / (1 - q)),
        initial_binding=outward(H),
        separation_lower=outward(clearance * H)[0],
        kappa=[left * SCALE // 1, ceil(right)],
        least_relative_period=outward(period),
        inertial_closure_at_this_period=(name == "eight"),
        word=word,
        cyclically_reduced=cyclic_reduce(word),
        cyclic_defects_zero_based=pattern(word),
        events=table,
        edge_order=["12", "13", "23"],
        **phase(name, data["end"], data["angles"]),
    )


def compute(name):
    return subprocess.check_output(
        [HERE / "build/arc", name, *map(str, CASES[name])], text=True
    )


def report(replay=False):
    ctx.prec = 336
    require(
        json.loads((HERE.parent / "inputs.json").read_text()) == dict(
            source_sha256=SOURCE,
            cases={key: list(v) for key, v in CASES.items()},
        ),
        "inconsistent input centres or source identity",
    )
    result = []
    for name in CASES:
        raw = (HERE / "records" / (name + ".txt")).read_text()
        if replay:
            require(compute(name) == raw, "different flow enclosures")
        result.append(audit(name, raw))
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--integrate", action="store_true")
    cli.add_argument("--json", action="store_true")
    args = cli.parse_args()
    rows = report(args.integrate)
    require(json.loads((HERE / "results.json").read_text()) == rows, "summary mismatch")
    if args.json:
        print(json.dumps(rows, indent=2))
    else:
        for row in rows:
            print(row["case"], row["word"], "kappa", row["kappa"], "/", SCALE)
        print("Fresh integrations." if args.integrate else "Stored flow enclosures assumed.")
