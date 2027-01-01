"""Fresh negative shooting controls. A failed inclusion does not exclude other roots."""

import subprocess
from decimal import Decimal, localcontext

import verify as v


def reject_shift(key, shift):
    a, b, c, t, w = v.CASES[key]
    with localcontext() as ctx:
        ctx.prec = 100
        moved = str(Decimal(t) + Decimal(shift))
    parameters = (a, b, c, moved, w)
    raw = subprocess.check_output([v.HERE / "build/arc", key, *map(str, parameters)], text=True)
    data = v.decode(raw)[2]
    try:
        v.inclusion(key, data, parameters)
    except ValueError as exc:
        v.require(str(exc) == "shooting inclusion failed", "unexpected rejection")
        return
    raise ValueError(f"{key} passed a shifted-centre test")


if __name__ == "__main__":
    v.ctx.prec = 336
    reject_shift("eight", "1e-11")
    reject_shift("fourteen", "1e-18")
    v.require(v.report()[1]["kappa"][0] > v.SCALE // 2, "missed 0.500 lower control")
    print(
        "Both displaced shooting tests failed inclusion. The fourteen-event lower bound excludes 0.500."
    )
