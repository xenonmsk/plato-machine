"""Separate numerical check over two symmetry quarters in physical time."""

import json
import sys
from decimal import Decimal as D
from decimal import localcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "asymmetric"))
from cartesian import residual, start  # noqa:E402


def check(row):
    mu = sum(map(D, row["mass"])) / 2
    z = {**row, "masses": [D(1), D(1), mu], "winding_12_13_23": [row["p"], row["n"], row["n"]]}
    err = max(map(abs, residual(z, start(z))))
    if err >= D("1e-20"):
        raise ValueError("physical-time discrepancy")
    return err


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 75
        print(
            "Maximum Cartesian residual",
            max(
                check(r["orbit"]) for r in json.loads((HERE / "sample/zero.json").read_bytes())
            ),
        )
