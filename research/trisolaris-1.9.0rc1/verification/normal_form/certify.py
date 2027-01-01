"""Verify or recompute the cubic section calculation for S2."""

import argparse
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from pathlib import Path

from flight import (
    HERE,
    RAYS,
    box,
    configure,
    decode,
    fly,
    half_map,
    load,
    outward,
    read_flow,
    recentered,
    request,
    require,
    unique,
)
from modes import direct_check, reduced, twist
from panel import CREDIT, EXAMPLES, identify

ROOT = HERE / "roots/S2.json"
PROFILES = {"full": (342, 100, 0.052), "centered": (342, 99, 0.052)}
GRID = 10**14


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bind(data, rows, mode, root=ROOT):
    require(len(rows) == 20, "wrong number of flights")
    for key, row in zip(RAYS, rows, strict=True):
        require(
            tuple(row["key"]) == key and tuple(row["profile"]) == PROFILES[mode], "wrong ray"
        )
        req = request(data, key, PROFILES[mode])
        require(
            row["source"] == digest(root)
            and row["request"] == hashlib.sha256(req.encode()).hexdigest(),
            "different input",
        )
        require(
            type(row["steps"]) is int and row["steps"] > 0 and Q(row["minimum_distance"]) > 0,
            "missing flight",
        )
        require(len(row["coefficients"]) == 32, "wrong shape")
        read_flow(row)


def integrate(data, mode, workers, root=ROOT):
    def job(key):
        profile = PROFILES[mode]
        return dict(**fly(data, key, profile), profile=list(profile), source=digest(root))

    with ThreadPoolExecutor(workers) as pool:
        return list(pool.map(job, RAYS))


def overlap(first, second):
    for a, b in zip(first, second, strict=True):
        for x, y in zip(read_flow(a), read_flow(b), strict=True):
            require(all(x[i].overlaps(y[i]) for i in range(4)), "control flight disjoint")


def consistent(T, U, d, d2):
    return d.overlaps(d2) and all(
        a.overlaps(b) for u, v in zip(T, U, strict=True) for a, b in zip(u, v, strict=True)
    )


def assess(proof, flights, root=ROOT):
    require(set(flights) in ({"centered"}, set(PROFILES)), "unknown flight set")
    data = recentered(proof)
    bind(data, flights["centered"], "centered", root)
    H = half_map(data, flights["centered"])
    A = reduced(proof)
    spec = proof["arithmetic"]["spectrum"]
    require(
        spec["classification"] == "simple_elliptic" and spec["nonresonant_through"] == 4,
        "spectrum",
    )
    z = list(map(box, spec["reciprocal_indices"]))
    T, d, areas = twist(A, H, z)
    U, d2 = direct_check(H, A, z)
    require(consistent(T, U, d, d2), "disjoint normal forms")
    wider = None
    if "full" in flights:
        bind(decode(proof), flights["full"], "full", root)
        overlap(flights["full"], flights["centered"])
        control = half_map(decode(proof), flights["full"])
        t0, d0, _ = twist(A, control, z)
        require(consistent(T, t0, d, d0), "control twist")
        wider = dict(
            twist=[[outward(x, 1) for x in row] for row in t0],
            determinant=outward(d0, 1),
            scale=1,
        )

    def store(t):
        return [[outward(x, GRID) for x in row] for row in t]

    e = outward(d, GRID)
    return dict(
        format="trisolaris.cubic-section.v1",
        credit=CREDIT,
        source_sha256=digest(root),
        scale=GRID,
        wider=wider,
        records_sha256=hashlib.sha256(
            json.dumps(flights, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest(),
        mode_order="increasing reciprocal index, positive imaginary part",
        signs=[1 if x > 0 else -1 for x in areas],
        twist=store(T),
        determinant=e,
        full_return=store(U),
        full_return_determinant=outward(d2, GRID),
        nonsingular=(e[0] > 0 or e[1] < 0),
        controls=sorted(flights),
        steps={name: sum(r["steps"] for r in rows) for name, rows in flights.items()},
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--integrate", action="store_true", help="recompute the centered jet")
    cli.add_argument("--control", action="store_true", help="also repeat the wider launch box")
    cli.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    cli.add_argument("-o", "--output", type=Path)
    args = cli.parse_args()
    if args.output:
        require(not args.output.exists(), "use a new output path")
    configure()
    proof = load(ROOT)
    identify(load(EXAMPLES / "proofs" / ROOT.name), proof)
    packed = json.loads((HERE / "flights.json").read_bytes(), object_pairs_hook=unique)
    require(set(packed) == set(PROFILES), "bad archived profiles")
    old = assess(proof, packed)
    require(
        old == json.loads((HERE / "result.json").read_bytes(), object_pairs_hook=unique),
        "report differs",
    )
    if args.integrate:
        fresh = {}
        for mode in ["centered", "full"] if args.control else ["centered"]:
            data = (decode if mode == "full" else recentered)(proof)
            fresh[mode] = integrate(data, mode, args.workers)
            overlap(packed[mode], fresh[mode])
        report = assess(proof, fresh)
        require(report["nonsingular"] == old["nonsingular"], "changed conclusion")
        print("Fresh cubic flights. Stored periodic root assumed.")
        if args.output:
            with args.output.open("x") as f:
                print(json.dumps(dict(report=report, flights=fresh), indent=2), file=f)
    else:
        require(
            not args.control and not args.output, "--control and --output require --integrate"
        )
        report = old
        print("Stored enclosures assumed. No integration.")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
