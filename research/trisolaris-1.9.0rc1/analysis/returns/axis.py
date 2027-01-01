"""Propose a reversible pair of launch cells using only S2's second mode."""

import json
import math
from fractions import Fraction as Q
from pathlib import Path

from forecast import B, coefficients, outward, potential, project, sha

HERE = Path(__file__).resolve().parent
GRID = 10**22
CANDIDATES = (6, 8, 10, 12, 16, 20, 24)


def prediction():
    c = coefficients()
    f = c["freq"][1]
    options = []
    for q in CANDIDATES:
        j = math.floor(float(q * f)) + 1
        gap = B(j) / q - f
        if math.gcd(j, q) == 1 and gap > 0:
            options.append((float(gap), q, j, gap))
    _, q, j, gap = min(options)
    assert all(gap < t[3] for t in options if t[1] != q)
    w = 2 * B.pi() * gap
    action = w / c["tau"][1, 1]
    r = action.sqrt()
    m = -c["e"].sqrt() * action * w / 4
    assert m < 0 and j % 2 == 1
    rows = []
    # Both phases are predicted. Small radial variations probe the same target.
    for factor in (100, 80, 120, 60):
        for s in (1, -1):
            x, y = project(c, [B(0), s * r * factor / 100], 2)
            e = potential(x, y, c["m"])
            T = q * (c["t"] * c["e"] * c["e"].sqrt() + m) / (e * e.sqrt())
            rows.append(dict(x=str(float(x)), y=str(float(y)), T=str(float(T))))
    radius = outward(r, GRID)
    return dict(
        format="s2.axis.v1",
        parent_plan=sha(HERE / "plan.json"),
        q=q,
        j=j,
        mode=2,
        scale=GRID,
        radius=radius,
        model=outward(m, GRID),
        prediction=[outward(m * 7 / 4, GRID)[0], outward(m / 4, GRID)[1]],
        signs=[-1, 1],
        along_percent=[55, 145],
        transverse_percent=65,
        seeds=rows,
    )


def score(row, shifts, points):
    """Exact rational check on unordered launch pair. Not a root solver."""
    rlo, rhi = [Q(x, row["scale"]) for x in row["radius"]]

    def classify(p):
        (a, b), (u, v) = p
        if not max(abs(a), abs(b)) * 100 < 65 * rlo:
            return 0
        if u * 100 > 55 * rhi and v * 100 < 145 * rlo:
            return 1
        if -v * 100 > 55 * rhi and -u * 100 < 145 * rlo:
            return -1
        return 0

    cells = sorted(map(classify, points)) == [-1, 1]
    low, high = [Q(x, row["scale"]) for x in row["prediction"]]
    lo, hi = shifts
    verdict = "unresolved" if lo <= 0 <= hi else ("negative" if hi < 0 else "positive")
    return dict(both=cells, sign=verdict, inside=low <= lo <= hi <= high)


if __name__ == "__main__":
    print(json.dumps(prediction(), indent=2))
