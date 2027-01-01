"""Exact bounds for independent rows, conditional on the supplied weights.

Each row polygon is a box cut by sum(w)=5/2. For a triple, det and adj
are affine in each row separately. If det has constant strict sign on the
vertex products, the inverse everywhere is a convex combination of the
vertex inverses: multiply each product weight by |det|, then normalize.
Thus the largest inverse infinity norm is attained at a vertex product.

For k rows, any included triple gives an upper bound. Matching witnesses
below certify sharpness for these data only. Each row is chosen separately.
No trajectory, simultaneous realization or existence is certified here.
"""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import ceil
from pathlib import Path

SOURCE = "ecfe60f3d5d9723c904e0a27d19a6167f3a2d64f5578ead1c976df0ee9cc403e"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def vertices(box, scale):
    # Work in scaled integers. Two coordinates are fixed at box endpoints.
    result = set()
    for i, j in combinations(range(3), 2):
        for a, b in product(box[i], box[j]):
            w = [0, 0, 0]
            w[i], w[j], w[3-i-j] = a, b, 5*scale//2-a-b
            if all(lo <= x <= hi for x, (lo, hi) in zip(w, box)):
                result.add(tuple(w))
    require(result, "Empty row polygon")
    return sorted(result)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(u, v):
    return tuple(u[i-2]*v[i-1] - u[i-1]*v[i-2] for i in range(3))


def upper(rows, scale):
    sign = best = 0
    for a, b, c in product(*rows):
        columns = cross(b, c), cross(c, a), cross(a, b)
        determinant = dot(a, columns[0])
        sign = sign or (1 if determinant > 0 else -1)
        require(sign*determinant > 0, "Singular triple or sign change")
        norm = max(sum(map(abs, row)) for row in zip(*columns))
        best = max(best, Fraction(scale*norm, abs(determinant)))
    return best


def verify(raw, report):
    require(sha256(raw).hexdigest() == report["sha256"] == SOURCE, "Weights digest")
    data = json.loads(raw)
    scale = data["scale"]
    require(scale == 10**32, "Unexpected scale")
    rows = {k: vertices(v["integral"], scale)
            for k, v in data["records"].items() if k != "s01"}
    triples = {t: upper([rows[a] for a in t], scale)
               for t in combinations(rows, 3)}
    cases = report["by_common_rows"]
    require(len(triples) == 56 and set(cases) == set("345678"), "Coverage")
    for k in range(3, 9):
        limit = max(min(triples[t] for t in combinations(keys, 3))
                    for keys in combinations(rows, k))
        case = cases[str(k)]
        w = case["witness"]
        names, x = w["keys"], list(map(Fraction, w["delta"]))
        require(len(names) == len(set(names)) == k and set(names) <= rows.keys(),
                "Distinct clock labels required")
        require(len(x) == 3 and sorted(w["order"]) == [0, 1, 2]
                and [x[i] for i in w["order"]] == sorted(x), "Coordinate order")
        # For these witnesses even single vertices suffice for the lower bound.
        chosen = [min(rows[a], key=lambda u: abs(dot(u, x))) for a in names]
        require(max(abs(dot(u, x)) for u in chosen) == scale, "Witness residual")
        require(max(map(abs, x)) == limit == Fraction(case["exact"]), "Sharp bound")
        require(ceil(limit) == case["bound"], "Ceiling")
        print(f"k={k}  exact upper = witnessed lower  ceiling={ceil(limit)}")


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    verify((here / "weights.json").read_bytes(),
           json.loads((here / "envelope.json").read_bytes()))
