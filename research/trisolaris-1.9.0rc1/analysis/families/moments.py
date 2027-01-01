"""Compare asymptotic estimates using individually bounded node moments."""

import argparse
import csv
import json
from fractions import Fraction as Q
from pathlib import Path
from statistics import median

from finite import Sources, displacement, load, midpoint, require


def study():
    rows, *_ = load(Sources())
    other, *_ = load(Sources(), measure=lambda nodes, err: displacement(nodes, err, 4))
    params = json.loads(Path(__file__).with_name("parameters.json").read_bytes())
    coeff = {p["parent"]: p["offset_coefficient"] for p in params}
    require(len(coeff) == len(params) == 27, "parent inventory")
    records = []
    for a, b in zip(rows, other, strict=True):
        require((a.name, a.parent, a.shift) == (b.name, b.parent, b.shift), "row alignment")
        u, w = a.offset, b.offset
        require(min(u[0], w[0]) > 0 and a.shift[0] * a.shift[1] > 0, "unresolved input")
        low, high = 2 * w[0] / (3 * u[1] ** 2), 2 * w[1] / (3 * u[0] ** 2)
        require(low <= high, "ratio")
        c = coeff[a.parent]
        actual = midpoint(a.shift)
        by_u = c * midpoint(u) ** 2
        by_w = 2 * c * midpoint(w) / 3
        records.append(
            dict(
                id=a.name,
                parent=a.parent,
                observed=actual,
                estimate_U2=by_u,
                estimate_W=by_w,
                error_U2=abs(by_u / actual - 1),
                error_W=abs(by_w / actual - 1),
                W_lo=str(w[0]),
                W_hi=str(w[1]),
                ratio_lo=str(low),
                ratio_hi=str(high),
            )
        )
    return records


def summarize(rows):
    return dict(
        rows=len(rows),
        median_U2=median(r["error_U2"] for r in rows),
        median_W=median(r["error_W"] for r in rows),
        worst_W=max(r["error_W"] for r in rows),
        lower_error_W=sum(r["error_W"] < r["error_U2"] for r in rows),
        ratio_above_one=sum(Q(r["ratio_lo"]) > 1 for r in rows),
        ratio_below_one=sum(Q(r["ratio_hi"]) < 1 for r in rows),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-o", "--output", type=Path)
    opt = p.parse_args()
    rows = study()
    print(
        json.dumps(
            {
                k: summarize([r for r in rows if (r["parent"] == 1) == (k == "A01")])
                for k in ("A01", "atlas")
            },
            indent=2,
        )
    )
    if opt.output:
        with opt.output.open("x", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
