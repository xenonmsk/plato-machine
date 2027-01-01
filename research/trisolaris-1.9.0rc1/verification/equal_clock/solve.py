"""Solve for the third mass of two periodic motions of equal least period."""

import argparse
import json
import sys
from fractions import Fraction as Q
from hashlib import sha256
from math import ceil, gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "clock_crossing"))
from bridge import B, S, apply, inverse, inverse_bounds, need, parse, period, sheet  # noqa: E402
from discover import trajectory  # noqa: E402
from domain import CASES, fit, mesh  # noqa: E402
from verify import ARCHIVE, REPORT, encode, run  # noqa: E402

RAW = HERE / "receipts.json"
SAMPLE_PROFILES = {(3, 1): (63, 56), (2, 1): (73, 65), (3, 2): (83, 74)}


def digest(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def sources():
    raw = ARCHIVE.read_bytes()
    data = json.loads(raw)
    ref = json.loads(REPORT.read_bytes())
    need(ref["sha256"] == sha256(raw).hexdigest(), "rectangle digest")
    need(run(data) == ref["studies"], "rectangle replay")
    return {case[:2]: (case, record) for case, record in zip(CASES, data, strict=True)}


def region(args):
    need(len(args) == 4 and all(type(i) is int for i in args), "four integers required")
    a, b, p, n = args
    need((a, b) in SAMPLE_PROFILES, "unsupported inner masses")
    need(p > 0 and n > 0 and gcd(p, n) == 1, "positive coprime counts required")
    case = next(z for z in CASES if z[:2] == (a, b))
    q = Q(p, n)
    need(case[2] <= q <= case[2] + 1, "outside verified ratio range")
    return a, b, q, n


def predict(args):
    a, b, q, _ = region(args)
    # These are exploratory Newton steps. The implicit box and signs
    # are checked afresh at the resulting dyadic centre.
    c = Q(6 - a - b)
    for _ in range(7):
        direct, Tp, Dp = trajectory(a, b, q, 1, c)
        retro, Tm, Dm = trajectory(a, b, q, -1, c)
        need(Dm != Dp, "zero predictor derivative")
        change = Q(round((Tm - Tp) * S / (Dm - Dp)), S)
        if abs(change) < Q(1, 10**31):
            return [int(x * S) for x in [c] + direct + retro]
        c -= change
    raise ValueError("mass correction failed")


def intersect(u, v):
    return B(max(u.l, v.l), min(u.r, v.r))


def refine(center, flight, mass_offset):
    # Recover each dz/dc from the same interval Jacobian, then propagate
    # the much smaller mass root interval rather than the entire slab.
    _, J, F, _ = parse(flight[-1][1], True)
    C = inverse(J)
    R = [
        [B(i == j) - sum((C[i][k] * J[k][j] for k in range(4)), B(0)) for j in range(4)]
        for i in range(4)
    ]
    slope = inverse_bounds([-z for z in apply(C, F)], R)
    post = flight[4]
    return [
        (B(u - post, u + post) + v * mass_offset).floor_grid(S)
        for u, v in zip(center, slope, strict=True)
    ]


def launch(a, b, m, q, n, sign, z):
    v, w, e, h = z
    M = a + b
    H = M + m
    masses = (B(a), B(b), m)
    E = (
        a * b
        + m * e * (B(a) / (1 + e * b / M) + B(b) / (1 - e * a / M))
        - v * v * a * b / 2
        - w * w * M * M * m / (2 * H * e * e)
    )
    need(E.l > 0, "binding")

    def reconstruct(x, y):
        return [-m * y / H - b * x / M, -m * y / H + a * x / M, M * y / H]

    x = reconstruct(E, E / e)
    speed = (B(M) / E).sqrt()
    vy = reconstruct(v * speed, w * speed / e)
    T, _ = period(a, b, B(q), sign, z + [m], [B(0)] * 4)
    period_box = (T * n).floor_grid(S)
    for values in (x, vy):
        total = sum(w * t for w, t in zip(masses, values, strict=True))
        need(total.l <= 0 <= total.r, "barycentre")
    j = sum(c * y * v for c, y, v in zip(masses, x, vy, strict=True))
    need((sign * j).l > 0, "momentum sign")
    K = sum(w * x * x / 2 for w, x in zip(masses, vy, strict=True))
    U = sum(masses[i] * masses[j] / (x[j] - x[i]) for i, j in ((0, 1), (0, 2), (1, 2)))
    need((K - U).l <= -1 <= (K - U).r, "energy")
    return dict(
        windings=[int(q * n), sign * n, sign * n],
        x=[encode(u, 32) for u in x],
        vy=[encode(u, 32) for u in vy],
        angular_momentum=encode(j, 26),
    ), period_box


def solve(source, args, center=None, records=None, integrate=False):
    a, b, q, n = region(args)
    if center is None:
        center = predict(args)
    need(
        len(center) == 9 and all(type(x) is int and abs(x) < 2**252 for x in center),
        "bad centre",
    )
    if records is not None:
        need(
            len(records) == 2
            and all(len(row) == 2 and all(isinstance(x, str) for x in row) for row in records),
            "bad record",
        )
    case, rectangle = source[a, b]
    power, mass_power = SAMPLE_PROFILES[a, b]
    c, *data = [Q(t, S) for t in center]
    rad, span = Q(1, 2**power), Q(1, 2**mass_power)
    k = case[2]
    need(Q(case[3]) < c - span < c + span < Q(case[4]), "mass bracket outside rectangle")
    shots = []
    centers = []
    for i, sign in enumerate((1, -1)):
        z = data[4 * i : 4 * i + 4]
        centers.append(z)
        # Bind this q and the full mass slab to the existing affine sheet.
        X, dq, dc = fit(a, b, k, sign, rectangle["local"][0]["center"])
        widths = next(mesh(case))[3]
        for val, x, y, w, r in zip(z, X, dq, dc, widths, strict=True):
            affine = x + (q - k) * y + (c - (6 - a - b)) * w
            need(
                abs(val - affine) + rad + span * abs(w) < r, "not contained in the affine tube"
            )
        proof = (None, None) if integrate or records is None else records[i]
        shots.append(sheet((a, b, q, B(q), c, rad, span), sign, z, *proof))
    raw = [r[-1] for r in shots]
    if records is not None:
        need(raw == records, "fresh flight mismatch")
    gap = shots[1][0] - shots[0][0]
    rate = shots[1][1] - shots[0][1]
    need(rate.l > 0, "unresolved clock derivative")
    need((gap - span * rate).r < 0 < (gap + span * rate).l, "no sign change")
    delta = (-gap / rate).floor_grid(S)
    root = c + delta
    need(delta.size() < span, "mass inclusion")
    launches = []
    common = None
    for sign, z, flight in zip((1, -1), centers, shots, strict=True):
        box = refine(z, flight, delta)
        need(
            all((x - v).size() < rad for x, v in zip(box, z, strict=True)),
            "launch outside tube",
        )
        state, T = launch(a, b, root, q, n, sign, box)
        launches.append(state)
        T = intersect(T, n * (flight[0] + flight[1] * delta))
        common = T if common is None else intersect(common, T)
    need(common.l > 0, "period")
    witness = dict(inputs=list(args), center=center, flights=raw)
    return dict(
        format="equal-clock-v1",
        source="common-mass half-turn inclusion",
        receipt=witness,
        sha256=digest(witness),
        energy=-1,
        G=1,
        inner_masses=[a, b],
        ratio=str(q),
        mass=encode(root, 42),
        period=encode(common, 30),
        mass_bracket=encode(B(c - span, c + span), 34),
        mass_derivative_per_outer_turn=encode(rate, 32),
        normalized_contraction_upper=[ceil(t[3] * 10**9) for t in shots],
        scale=10**9,
        launches=launches,
    )


def reproduce(source, saved, integrate=False):
    r = saved["receipt"]
    need(saved["sha256"] == digest(r), "receipt digest")
    current = solve(source, r["inputs"], r["center"], r["flights"], integrate)
    need(digest(saved) == digest(current), "certificate mismatch")
    return current


def validate_sample(dataset):
    """Fixed test set with strict interval consequences relative to earlier work."""
    need(len(dataset) == 9, "incomplete sample")
    parent = json.loads(REPORT.read_bytes())["studies"]
    for i, case in enumerate(CASES):
        a, b, k = case[:3]
        mid, near, long = dataset[3 * i : 3 * i + 3]
        first = parent[i]["local"][0]["crossing_mass_at_center_ratio"]
        ratio = parent[i]["local"][1]["rational_examples"][0]
        target = 10**23 + 1
        for row, p, n in (
            (mid, 2 * k + 1, 2),
            (near, ratio["inner"], ratio["outer"]),
            (long, k * target + 1, target),
        ):
            need(row["receipt"]["inputs"] == [a, b, p, n], "changed test input")
            low, high = map(Q, row["mass"])
            need(0 <= high - low < Q(1, 10**30), "insufficient mass resolution")
            need(max(row["normalized_contraction_upper"]) < 173000000, "weak contraction")
            start, end = map(Q, row["period"])
            need(
                0 < start <= end and (end - start) / start < Q(25, 10**34),
                "weak period enclosure",
            )
        if (a, b) == (3, 2):
            low, high = map(Q, near["mass"])
            need(
                Q(57587920, 10**31) < 1 - high <= 1 - low < Q(57587926, 10**31),
                "mass correction",
            )
        # The direct branch has the smaller period at the old mass for
        # this selected near-threshold ratio. A reduction cancels the gap.
        need(Q(near["mass"][1]) < 6 - a - b, "unresolved correction direction")
        need(
            Q(first[1]) < Q(long["mass"][0]) and Q(long["mass"][1]) < Q(near["mass"][0]),
            "unresolved displacement",
        )
        need(Q(near["mass"][1]) < Q(mid["mass"][0]), "coincident targets")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument(
        "--pair",
        metavar=("A", "B", "P", "N"),
        type=int,
        nargs=4,
        help="solve for a new outer mass at exact P/N",
    )
    mode.add_argument("--verify", type=Path, help="check a saved pair")
    cli.add_argument("--output", type=Path, help="write one certificate to a new file")
    cli.add_argument(
        "--integrate",
        action="store_true",
        help="recompute the four local flight enclosures of each saved pair",
    )
    args = cli.parse_args()
    if args.pair:
        region(args.pair)
    if args.output and not (args.pair or args.verify):
        cli.error("select one pair")
    if args.pair and args.integrate:
        cli.error("--pair always integrates")
    src = sources()
    if args.pair:
        result = solve(src, args.pair)
    elif args.verify:
        if not args.integrate:
            print(
                "Stored flow enclosures assumed. Use --integrate for a fresh local check.",
                file=sys.stderr,
            )
        result = reproduce(src, json.loads(args.verify.read_bytes()), args.integrate)
    else:
        dataset = json.loads(RAW.read_bytes())
        validate_sample(dataset)
        for row in dataset:
            result = reproduce(src, row, args.integrate)
            print(*result["inner_masses"], result["ratio"], *result["mass"], *result["period"])
        print(
            "Fresh local flights, stored parent rectangle enclosures."
            if args.integrate
            else "Stored flow and derivative enclosures assumed."
        )
        return
    if args.output:
        with args.output.open("x") as f:
            print(json.dumps(result, indent=2), file=f)
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, ArithmeticError, KeyError, TypeError, IndexError, OSError) as exc:
        sys.exit(f"Unresolved: {exc}")
