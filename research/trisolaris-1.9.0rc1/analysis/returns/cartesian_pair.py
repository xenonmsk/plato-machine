"""Separate Cartesian check of the narrow period gap at Sofia parent 28.

Time hints are rounded before flight. This uses the archived initial nodes.
The new integrations are numerical and do not enter the interval proof.
"""

import argparse
import hashlib
import json
import sys
from decimal import Decimal as D
from decimal import localcontext
from pathlib import Path

BASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BASE / "verification"))
from precision_check import integrate, require  # noqa: E402


def read(word):
    m, e = map(int, word.split(":"))
    return D(m) * D(2) ** e


def arc(row, binding, right, digits, factor):
    a, b, u, v, d0, d1 = map(read, row)
    w = -(2 * a + b) * v / (a + 2 * b)
    pot = 1 / (b - a) - 1 / (2 * a + b) + 1 / (a + 2 * b)
    h = (4 * (pot - binding) - 3 * u * u - 4 * (v * v + v * w + w * w)).sqrt()
    x = (h - u) / 2
    if right:
        a, b, u, v, x, w = -b, -a, x, w, u, v
    scale = binding.sqrt()
    q = [a * binding, D(0), b * binding, D(0), (-a - b) * binding, D(0)]
    z = q + [r / scale for r in (u, v, x, w, -u - x, -v - w)]
    # Only the first 31 decimal places of each time are used.
    target = (d1 if right else d0) * binding * scale
    hint = target.quantize(D("1e-31"))
    path, metrics = integrate(z, hint, digits, factor, 10000, parts=1)
    end = path[0]
    K = sum(v * v for v in end[6:]) / 2
    dil = sum(r * v for r, v in zip(end[:6], end[6:], strict=True))
    require(K < D("0.5"), "poor section derivative")
    t = hint + dil / (1 - K)
    return t, dict(
        hint=str(hint),
        time=str(t),
        error_vs_center=str(t - target),
        kinetic=str(K),
        energy_drift=str(metrics["energy_error"]),
        steps=metrics["steps"],
    )


def verify(sign, digits, factor, second=False):
    tag = ".second" if second else ""
    p = BASE / "atlas/controls/period-pair" / f"S0028_41_30_{sign}{tag}.json"
    data = json.loads(p.read_bytes())
    require(len(data["center"]) == 41, "wrong number of nodes")
    energy = -read(data["energy"])
    rows = [arc(r, energy, j, digits, factor) for r in data["center"] for j in range(2)]
    total = 2 * sum(t for t, _ in rows)
    hints = 2 * sum(D(x["hint"]) for _, x in rows)
    return dict(
        sign=sign,
        input_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
        time=str(total),
        rounded_hint_sum=str(hints),
        legs=[r for _, r in rows],
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-o", type=Path, required=True)
    p.add_argument("--digits", type=int, default=64)
    p.add_argument("--factor", type=float, default=0.138)
    p.add_argument(
        "--second",
        action="store_true",
        help="use the independently refined set of node centres",
    )
    args = p.parse_args()
    with localcontext() as ctx:
        ctx.prec = 125
        require(not args.o.exists(), "use a new file")
        a, b = [verify(i, args.digits, args.factor, args.second) for i in (-1, 1)]
        diff = D(a["time"]) - D(b["time"])
        report = dict(
            method="Cartesian re-integration, rounded times, single Newton event correction",
            scope="numerical check on supplied shooting starts",
            digits=args.digits,
            factor=args.factor,
            difference=str(diff),
            flights=[a, b],
            credit="Plato machine (by Konstantin Maltsev). AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2.",
        )
        with args.o.open("x") as f:
            print(json.dumps(report, indent=2), file=f)
        print("Numerical difference", diff)


if __name__ == "__main__":
    main()
