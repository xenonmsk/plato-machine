"""Recover the archive's wide launches after the direct and radial trials."""

import argparse
import gzip
import json
import sys
from decimal import Decimal as D
from decimal import getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "numerical"))
from review import RECORDED, read, validate  # noqa: E402
from s2shoot import MASSES, require, stage  # noqa: E402

ROUTE = {
    "22-control": (22, 5),
    "22-counter": (22, 3),
    "26-negative-5": (26, 5),
    "26-positive-307": (26, 307),
}


def candidate(name):
    q, k = ROUTE[name]
    if k == 307:
        rays = json.loads(gzip.decompress((HERE / "rays.json.gz").read_bytes()))
        require(
            [(x["q"], x["index"]) for x in rays]
            == [(v, j) for v in (22, 26, 38) for j in range(308)],
            "incomplete radial trials",
        )
        r = next(t for t in rays if t["q"] == q and t["index"] == k)
        require(
            r["ray"] == [200, -20]
            and r["zone"] == "positive"
            and r["same_word"]
            and D(r["shift"]) > 0,
            "radial source",
        )
    else:
        table = validate(read(RECORDED))
        r, _ = table[q, "negative", k]
    return tuple(map(D, r["z"]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("trial", choices=ROUTE)
    p.add_argument("-o", "--output", type=Path, required=True)
    args = p.parse_args()
    require(not args.output.exists(), "choose a new output")
    getcontext().prec = 100
    history = []
    x = stage(candidate(args.trial), "middle", 10, "1e-14", history)
    x = stage(x, "wide", 8, "1e-43", history)
    root = dict(x=str(x[0]), y=str(x[1]), T=str(x[2]), masses=list(MASSES), G=1)
    with args.output.open("x") as f:
        print(json.dumps(root, indent=2), file=f)
    print("Numerical only. No interval validation.")


if __name__ == "__main__":
    main()
