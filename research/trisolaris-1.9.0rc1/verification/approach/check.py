"""Bound full-period minima on a certified Newtonian rest-to-rest motion."""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "arb_mass"
sys.path.insert(0, str(BASE))
from prove import CREDIT, dyadic, inspect, parse, unique  # noqa: E402
from rational import Interval as Box  # noqa: E402
from rational import require  # noqa: E402

NATIVE = HERE / "build" / "measure"
FORMAT = "trisolaris.full-period-minima.v1"
QUANTITIES = ("shortest", "second", "inertia")
CASES = ("S1", "S2", "S3", "S4", "S5", "S6", "S7", "row17", "s01", "target", "unequal")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    return json.loads(path.read_bytes(), object_pairs_hook=unique)


def canonical(data):
    return json.dumps(data, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()


def exact(n):
    with localcontext() as c:
        c.prec = 1024
        s = format(Decimal(n.numerator) / Decimal(n.denominator), "f")
    require(Q(s) == n and len(s) < 1200, "cannot encode exact center")
    return s


def bounds(box, digits=18):
    """Outward rounding to decimal strings at a fixed absolute resolution."""
    scale = 10**digits

    def fmt(n):
        i, j = divmod(abs(n), scale)
        return ("-" if n < 0 else "") + str(i) + "." + str(j).zfill(digits)

    return [fmt(floor(box.lo * scale)), fmt(ceil(box.hi * scale))]


def order(edges, j):
    require(0 <= j < 3 and len(edges) == 3, "invalid distance order")
    return Box(sorted(v.lo for v in edges)[j], sorted(v.hi for v in edges)[j])


def inertia(weights, total, squares):
    return sum((w * r for w, r in zip(weights, squares, strict=True)), Box(0)) / total


def decide(value, cutoff):
    """Classify a closed lower bound, retaining unresolved cases."""
    require(cutoff > 0, "positive cutoff required")
    return (
        "holds" if value.lo >= cutoff else ("violated" if value.hi < cutoff else "unresolved")
    )


def balls(words, n):
    require(len(words) == n * 4, "wrong arity")
    result = []
    for i in range(0, len(words), 4):
        m = dyadic(*words[i : i + 2])
        r = dyadic(*words[i + 2 : i + 4])
        require(r >= 0, "negative radius")
        result.append(Box(m - r, m + r))
    return result


def decode(log):
    rows = [r.split() for r in log.splitlines()]

    def take(n, prefix, count):
        require(n < len(rows) and rows[n][: len(prefix)] == prefix, "wrong record ordering")
        return balls(rows[n][len(prefix) :], count)

    require(rows and len(rows[0]) == 15, "missing cover")
    steps, splits = map(int, rows[0][1:3])
    require(1 < steps <= 100000 and 0 <= splits <= 4096, "invalid flight size")
    half, end, energy = take(0, ["approach_cover", str(steps), str(splits)], 3)
    count = (steps + 127) // 128
    require(len(rows) == 2 * count + 6, "incomplete block cover")
    lows = [
        take(i + 1, ["approach_block", str(i), str(min(128, steps - 128 * i))], 3)
        for i in range(count)
    ]
    nodes = [take(count + 1 + i, ["approach_node", str(i)], 3) for i in range(count + 1)]
    terminal = take(2 * count + 2, ["approach_terminal"], 3)
    observations = [take(2 * count + 3 + i, ["approach_witness", str(i)], 4) for i in range(3)]
    require(
        all(x.lo == x.hi and x.lo > 0 for v in lows + [terminal] for x in v),
        "no strict lower bound",
    )
    require(nodes[0][0].lo == nodes[0][0].hi == 0 and nodes[0][2].contains(0), "initial node")
    require(
        nodes[-1][0].endpoints() == half.endpoints() and nodes[-1][2].contains(0),
        "terminal node",
    )
    require(
        all(a[0].hi < b[0].lo for a, b in zip(nodes, nodes[1:])), "node times not increasing"
    )
    require(all(v[1].lo > 0 for v in nodes), "unresolved inertia")
    require(all(v[0].lo <= v[1].hi for v in lows + [terminal]), "inconsistent pairwise bounds")
    return steps, splits, half, end, energy, lows, nodes, terminal, observations


def shooting_box(proof):
    data = proof["arithmetic"]
    m = [Box(*pair) for pair in data["mass_box"]]
    roots = [Box(*data["root_box"][k]) for k in ("x", "y", "half")]
    return m, roots


def potential(m, X, Y):
    a, b, c = m
    return (
        a * b
        + a * c / ((X + Q(1, 2)).square() + Y.square()).sqrt()
        + b * c / ((X - Q(1, 2)).square() + Y.square()).sqrt()
    )


def factors(m):
    a, b, c = m
    weights = [a * c, b * c, a * b]
    total = a + b + c
    # The smallest sum of two weights is S-W, W the largest weight.
    # Extremise the weight sums independently before division.
    pair_lower = sum(sorted(v.lo for v in weights)[:2]) / total.hi
    triangle_upper = (sum(v.hi for v in weights) + 3 * max(v.hi for v in weights)) / total.lo
    return weights, total, pair_lower, triangle_upper


def summarize(proof, log):
    steps, splits, half, end, scale, blocks, nodes, tail, samples = decode(log)
    require(proof["least_labelled_period"] is True, "need a least-period proof")
    masses, (x, y, T) = shooting_box(proof)
    require(
        half.lo <= T.lo <= T.hi <= half.hi and end.contains((T.lo + T.hi) / 2),
        "terminal time coverage",
    )
    expected = potential(masses, x, y)
    require(scale.lo > 0 and expected.overlaps(scale), "independent energy check")
    e = Box(max(expected.lo, scale.lo), min(expected.hi, scale.hi))
    time_factor = e * e.sqrt()
    period = T * time_factor * 2
    require(period.overlaps(Box(*proof["arithmetic"]["T_star"])), "normalized period")
    weights, M, c_low, c_high = factors(masses)
    launch = inertia(
        weights,
        M,
        [(x + Q(1, 2)).square() + y.square(), (x - Q(1, 2)).square() + y.square(), Box(1)],
    )
    require(launch.overlaps(nodes[0][1]), "wrong initial inertia")
    _, raw = parse(proof["output"])
    r, s, u, v = [raw[k] for k in ("rx", "ry", "sx", "sy")]
    terminal = inertia(
        weights,
        M,
        [r.square() + s.square(), u.square() + v.square(), (r - u).square() + (s - v).square()],
    )
    require(terminal.overlaps(nodes[-1][1]), "wrong terminal inertia")
    lower = [min(v[i].lo for v in blocks + [tail]) for i in range(3)]
    sample_rows = []
    for time, *squares in samples:
        require(0 <= time.lo <= time.hi < 2 * T.lo, "sample time outside the orbit")
        require(all(v.lo > 0 for v in squares), "unresolved sample distance")
        ordered = [order(squares, i) for i in range(3)]
        require(
            ordered[2].lo <= (ordered[0].sqrt() + ordered[1].sqrt()).square().hi,
            "triangle inequality",
        )
        a, b = ordered[:2]
        seen = [a, b, inertia(weights, M, squares)]
        require(
            all(lo <= sample.hi for lo, sample in zip(lower, seen, strict=True)),
            "sample contradicts a global bound",
        )
        sample_rows.append((time, seen))
    times = {}
    uppers = []
    for j, name in enumerate(QUANTITIES):
        time, seen = min(sample_rows, key=lambda row: row[1][j].hi)
        times[name] = bounds(time * time_factor)
        uppers.append(seen[j].hi)
    require(lower[0] <= uppers[1] and uppers[0] <= uppers[1], "wrong order statistics")
    require(min(n[1].hi for n in nodes) >= lower[2], "minimum above a node")
    # Refine with geometric and trajectory inequalities. The maxima may
    # be attained at different points, so use only one-way implications.
    require(raw["distance"].lo ** 2 <= uppers[0], "conflicting distance bounds")
    lower[2] = max(lower[2], c_low * lower[1])
    lower[1] = max(lower[1], lower[2] / c_high, lower[0])
    nearest, second, moment = [Box(a, b) for a, b in zip(lower, uppers, strict=True)]
    require(
        moment.lo <= c_high * second.hi and c_low * second.lo <= moment.hi,
        "inconsistent second distance and inertia",
    )
    minima = [nearest.sqrt() * e, second.sqrt() * e, moment * e.square()]
    arcs = []
    for i, v in enumerate(blocks):
        lo = [a.lo for a in v]
        if i + 1 == len(blocks):
            lo = [min(a, b.lo) for a, b in zip(lo, tail, strict=True)]
        t, J, D = nodes[i]
        tend, Jend, _ = nodes[i + 1]
        require(lo[2] <= min(J.hi, Jend.hi), "node outside a block")
        # sqrt(I) is the norm in the mass metric. Its speed cannot exceed
        # sqrt(2 K), K=U-e, and every pair has distance >= sqrt(lo[0]).
        k = sum(weights, Box(0)) / Box(lo[0]).sqrt() - e
        require(k.hi >= 0, "negative kinetic ceiling")
        root = J.sqrt() + (tend - t) * Box(2 * k.hi).sqrt()
        top = root.hi**2
        second_hi = top / c_low
        arcs.append(
            dict(
                first_step=i * 128,
                steps=min(128, steps - i * 128),
                start=bounds(time_factor * t),
                node_I=bounds(J * e.square()),
                node_D=bounds(D * e.sqrt()),
                I=bounds(Box(lo[2], top) * e.square()),
                second=bounds(Box(lo[1], second_hi).sqrt() * e),
                shortest_lower=bounds(Box(lo[0]).sqrt() * e)[0],
            )
        )
    return dict(
        chart="labelled 13,23 relative Cartesian vectors, G=1, centre of mass at rest",
        energy=-1,
        angular_momentum=0,
        initial_binding=bounds(e),
        mass_center=proof["release"]["masses"],
        mass_radius_bits=proof["parameters"][-1],
        period=bounds(period),
        forward_steps=steps,
        refinements=splits,
        minimum={k: bounds(m) for k, m in zip(QUANTITIES, minima, strict=True)},
        witness_time=times,
        geometric_factors=bounds(Box(c_low, c_high)),
        path="forward to terminal rest, reverse with t -> P-t and D -> -D",
        forward_blocks=arcs,
        terminal=dict(
            time=bounds(T * time_factor),
            correction=bounds((T - end) * time_factor),
            node_I=bounds(nodes[-1][1] * e.square()),
            node_D=bounds(nodes[-1][2] * e.sqrt()),
        ),
    )


def parameters(proof):
    _, balls_table = parse(proof["output"])
    center = [exact(balls_table[k].lo) for k in ("x", "y", "half")]
    b, n, m, r, h, _, mb = proof["parameters"]
    return center + proof["release"]["masses"] + list(map(str, (b, n, m, r, h, mb)))


def measure(proof):
    run = subprocess.run([NATIVE, *parameters(proof)], text=True, capture_output=True)
    require(run.returncode == 0, run.stderr.strip() or "approach worker failed")
    return run.stdout


def record(root_path, proof, log, worker_sha):
    require(
        len(worker_sha) == 64 and all(c in "0123456789abcdef" for c in worker_sha),
        "worker digest",
    )
    require(type(log) is str and len(log) < 10000000 and log.endswith("\n"), "missing log")
    result = summarize(proof, log)
    require(result["forward_steps"] == proof["counts"]["steps"], "different shooting mesh")
    return dict(
        format=FORMAT,
        credit=CREDIT,
        receipt_sha256=sha(root_path.read_bytes()),
        launch_sha256=proof["input_sha256"],
        worker_sha256=worker_sha,
        flow_sha256=sha(log.encode()),
        approach_log=log,
        summary=result,
    )


def check(launch, receipt, packet=None, integrate=False):
    """Inspect an inherited mass proof or a monitored scaled-return receipt."""
    root = read(receipt)
    archived = None
    if "approach_log" in root:
        require(not packet, "scaled receipts already include their monitor")
        sys.path.insert(0, str(HERE.parent / "return_proof"))
        try:
            import proof as scaled
        finally:
            sys.path.pop(0)
        verified = scaled.inspect(launch, root)
        require(
            verified["monitors"] in ("all", "arb"), "choose a return proof with approach nodes"
        )
        archived = record(
            receipt, verified, verified["approach_log"], verified["native_sha256"]
        )
        if integrate:
            opts = verified["parameters"]
            fresh = scaled.prove(
                launch,
                verified["profile"],
                opts[3],
                opts[5],
                mode=verified["monitors"],
                mass_bits=opts[6],
            )
            require(canonical(fresh) == canonical(verified), "scaled replay differs")
        return archived
    verified = inspect(launch, root)
    if packet:
        data = read(packet)
        archived = record(receipt, verified, data["approach_log"], data["worker_sha256"])
        require(canonical(archived) == canonical(data), "archive or arithmetic changed")
    if not integrate:
        require(archived is not None, "supply a packet or run --integrate")
        return archived
    fresh = record(receipt, verified, measure(verified), sha(NATIVE.read_bytes()))
    if archived:
        for key in QUANTITIES:
            left = Box(*archived["summary"]["minimum"][key])
            right = Box(*fresh["summary"]["minimum"][key])
            require(left.overlaps(right), "disjoint minima on replay")
    return fresh


def stock(name, integrate=False):
    require(name in CASES, "unsupported example")
    f = name + ".json"
    return check(
        BASE / "examples" / "inputs" / f,
        BASE / "examples" / "proofs" / f,
        HERE / "examples" / f,
        integrate,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    select = p.add_mutually_exclusive_group()
    select.add_argument("--case", choices=CASES, help="default S2")
    select.add_argument("--all", action="store_true")
    select.add_argument("--launch", type=Path)
    p.add_argument(
        "--receipt", type=Path, help="a positive-mass root receipt or monitored scaled return"
    )
    p.add_argument("--packet", type=Path, help="stored full-period measurement")
    p.add_argument(
        "--integrate",
        action="store_true",
        help="replay the flow instead of trusting its bounds",
    )
    for key in QUANTITIES:
        p.add_argument("--" + key, type=Q, help="positive rational lower cutoff at E = -1")
    p.add_argument("-o", "--output", type=Path, help="new directory for packets and verdicts")
    args = p.parse_args()
    require(
        bool(args.launch) == bool(args.receipt) and (not args.packet or args.launch),
        "need --launch and --receipt together",
    )
    if args.output:
        args.output.mkdir()
    labels = ("custom",) if args.launch else CASES if args.all else (args.case or "S2",)
    cuts = {key: getattr(args, key) for key in QUANTITIES if getattr(args, key) is not None}
    require(all(v > 0 for v in cuts.values()), "use positive cutoffs")
    reports = {}
    print("New flow evaluation." if args.integrate else "Stored flow enclosures assumed.")
    print("G = 1, E = -1. Labelled motions at rest. Root receipts required.")
    for label in labels:
        data = (
            check(args.launch, args.receipt, args.packet, args.integrate)
            if args.launch
            else stock(label, args.integrate)
        )
        m = data["summary"]["minimum"]
        decisions = {
            k: dict(cutoff=str(v), status=decide(Box(*m[k]), v)) for k, v in cuts.items()
        }
        print(label, *[f"{k}=[{a[0]}, {a[1]}]" for k, a in m.items()])
        if decisions:
            print("  " + " ".join(f"{k} {v['status']}" for k, v in decisions.items()))
        reports[label] = dict(minimum=m, tests=decisions)
        if args.output:
            (args.output / (label + ".json")).write_text(json.dumps(data, indent=2) + "\n")
    if args.output:
        (args.output / "verdicts.json").write_text(json.dumps(reports, indent=2) + "\n")


if __name__ == "__main__":
    try:
        main()
    except (ArithmeticError, ValueError, KeyError, TypeError, IndexError, OSError) as exc:
        raise SystemExit("No conclusion: " + str(exc))
