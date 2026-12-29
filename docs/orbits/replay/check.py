"""Check the rendered polylines, including exact separation on every display chord."""

from decimal import Decimal
from pathlib import Path
from fractions import Fraction
from itertools import combinations
import json
import math
import sys

if __name__ != "__main__" or not __debug__ or len(sys.argv) not in (2, 3):
    raise SystemExit("Usage: python3 -IB check.py FRAMES [DENSER_REPLAY]")

SCALE = 10**8
NAMES = ["s1367", "s0919", "s0002", "s0068", "s0028_10_7_1",
         "s0002_15_8_-1", "s0068_7_3_1", "s1367_5_2_1", "s0919_9_1_1"]


def read(folder, name):
    doc = json.loads((Path(folder) / (name + ".json")).read_text(), parse_float=Decimal)
    assert doc["name"].lower() == name and doc["masses"] == [1, 1, 1]
    frames = doc["points"]
    n = len(frames) - 1
    assert n in (4096, 8192) and frames == frames[::-1]
    dense = sorted(
        [(i, v) for i, v in enumerate(frames)]
        + [(Fraction.from_float(float(s[0])), s[1:]) for s in doc["detail"]]
    )
    stamps = [s for s, p in dense]
    assert stamps[0] == 0 and stamps[-1] == n and len(set(stamps)) == len(dense)
    coords = []
    for j, (s, p) in enumerate(dense):
        assert s + dense[-1 - j][0] == n and p == dense[-1 - j][1]
        assert len(p) == 6 and all(t * SCALE == int(t * SCALE) for t in p)
        x = tuple(int(t * SCALE) for t in p)
        # Centroid sum may change by one unit of rounding in each coordinate.
        assert max(abs(sum(x[a::2])) for a in (0, 1)) <= 1
        coords.append(x)
    return stamps, coords, doc["period"]


def test_segment(a, b):
    # For two bodies the relative position interpolates as X+tD.
    # Its squared norm is minimized at clamp(-dot(X,D)/dot(D,D),0,1).
    lo = None
    for i, j in combinations((0, 2, 4), 2):
        x, y = a[i] - a[j], a[i + 1] - a[j + 1]
        x1, y1 = b[i] - b[j], b[i + 1] - b[j + 1]
        u, v = x1 - x, y1 - y
        d = u * u + v * v
        p = -(x * u + y * v)
        if p <= 0:
            sq = x * x + y * y
        elif p >= d:
            sq = x1 * x1 + y1 * y1
        else:
            sq = Fraction((x * v - y * u) ** 2, d)
        assert sq > 0
        lo = sq if lo is None else min(lo, sq)
    return lo


for name in NAMES:
    stamps, path, period = read(sys.argv[1], name)
    minimum = min(test_segment(a, b) for a, b in zip(path, path[1:]))
    print(
        name,
        "minimum on displayed linear segments",
        f"{math.sqrt(minimum) / SCALE:.9g}",
    )
    if len(sys.argv) == 3:
        tb, pb, period2 = read(sys.argv[2], name)
        assert period == period2

        # Compare at the combined breakpoints of two piecewise-linear traces.
        def fit(t, p, x, i):
            while t[i + 1] < x:
                i += 1
            f = float((x - t[i]) / (t[i + 1] - t[i]))
            return i, [a + (b - a) * f for a, b in zip(p[i], p[i + 1])]

        i = j = 0
        err = 0
        for x in sorted(set(stamps + tb)):
            i, a = fit(stamps, path, x, i)
            j, b = fit(tb, pb, x, j)
            err = max(err, max(abs(c - d) for c, d in zip(a, b)) / SCALE)
        print("  max coordinate difference", f"{err:.9g}")
        assert err < 0.00001
