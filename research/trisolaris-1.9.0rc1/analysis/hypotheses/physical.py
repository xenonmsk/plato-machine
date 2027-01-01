"""Independent numerical control in physical coordinates, without the signed time difference."""

import json
import sys
from decimal import Decimal as D
from decimal import localcontext

from jet import HERE, VERIFY, require

sys.path.insert(0, str(VERIFY / "asymmetric"))

# isort: split
from cartesian import residual, solve, start  # noqa:E402


def correct(row, time):
    p, n, _ = row["winding_12_13_23"]
    # Scale all masses by 1/H, lengths by 1/H² and times by H^(-5/2).
    H = D(sum(row["masses"]))
    scale = H * H * H.sqrt()
    z = start(row)
    x, y, u, w, _ = z
    z = [x / H**2, y / H**2, u * H.sqrt(), w * H.sqrt(), time / (2 * (p - n) * scale)]
    z[:4] = [D(f"{v:.17g}") for v in z[:4]]
    data = dict(row, masses=[D(m) / H for m in row["masses"]])
    h = D("1e-25")
    b = residual(data, z)
    cols = []
    for i in range(5):
        shifted = z.copy()
        shifted[i] += h
        cols.append([(s - t) / h for s, t in zip(residual(data, shifted), b, strict=True)])
    step = solve([list(r) for r in zip(*cols, b, strict=True)])
    updated = [x - y for x, y in zip(z, step, strict=True)]
    error = max(map(abs, residual(data, updated)))
    return updated[-1] * 2 * (p - n) * scale, error


def check(case):
    plus, minus = case["launches"]
    shared = sum(map(D, plus["period"] + minus["period"])) / 4
    t1, e1 = correct(plus, shared)
    t2, e2 = correct(minus, shared)
    low, high = map(D, case["T_minus_T_plus"])
    err = max(abs((t2 - t1) / x - 1) for x in (low, high))
    require(max(e1, e2) < D("1e-22"), "large Cartesian error")
    require(err < D("0.03"), "clock not reproduced")
    return t2 - t1, max(e1, e2), err


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 80
        for row in json.loads((HERE / "results.json").read_bytes())["cases"]:
            gap, res, err = check(row)
            print(
                row["abc_p_n"],
                f"gap={gap:.12e}, residual={res:.3e}, relative discrepancy={err:.3e}",
            )
