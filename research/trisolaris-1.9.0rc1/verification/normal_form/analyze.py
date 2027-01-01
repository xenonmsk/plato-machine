"""Enclose a cubic return near another isolated elliptic rest-to-rest root."""

import argparse
import json
from pathlib import Path

from certify import assess, configure, decode, digest, integrate, recentered, require, unique
from prove import inspect


def preconditions(proof):
    s = proof["arithmetic"]["spectrum"]
    require(
        s["classification"] == "simple_elliptic" and s["nonresonant_through"] == 4,
        "requires ellipticity and order-four nonresonance",
    )
    require(proof["least_labelled_period"] is True, "period unresolved")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("launch", type=Path)
    p.add_argument("root", type=Path)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--read", type=Path, help="inspect stored cubic flights")
    mode.add_argument("-o", "--output", type=Path, help="integrate and write a new packet")
    p.add_argument("--workers", type=int, choices=range(1, 9), default=1)
    p.add_argument("--control", action="store_true")
    opt = p.parse_args()
    configure()
    before = digest(opt.root)
    proof = inspect(opt.launch, json.loads(opt.root.read_bytes(), object_pairs_hook=unique))
    preconditions(proof)
    if opt.read:
        require(not opt.control, "--control applies only to new flights")
        packet = json.loads(opt.read.read_bytes(), object_pairs_hook=unique)
        result = assess(proof, packet["flights"], opt.root)
        require(result == packet["report"], "stored report differs")
        print("Stored root and cubic flights assumed.")
    else:
        require(not opt.output.exists(), "use a new output path")
        flights = {"centered": integrate(recentered(proof), "centered", opt.workers, opt.root)}
        if opt.control:
            flights["full"] = integrate(decode(proof), "full", opt.workers, opt.root)
        result = assess(proof, flights, opt.root)
        require(before == digest(opt.root), "changed periodic receipt")
        with opt.output.open("x") as f:
            print(json.dumps(dict(report=result, flights=flights), indent=2), file=f)
        print("New cubic flights. Stored root assumed.")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
