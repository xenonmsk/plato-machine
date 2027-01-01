"""Replay six equal-period pairs and three fixed-mass crossings in a second arithmetic."""

import argparse
import json
import math
from hashlib import sha256

from rectangle import CASES, cell, check, fit, integrate
from replay import AXES, HERE, OLD, RECORD, SOURCE, B, Q, boxpair, compute, require

SOURCE_SHA = "e2f331b41a74ccbd394853416a11cb9ac579e75ef92267d9e83acc6c2ded0113"
REFERENCE_SHA = "987f23ec60f09070301581121c3e5e6ee49b8d3740b4978fdf4ed452fe967447"
ANCHOR_SHA = "dea64c1ab4894fa480f3e4b4d14887b8cb8604d70a18d3e80319675f798cb83c"
ORIGINAL = [
    ("5e-7", "1e-7", "4e-7", "5e-6"),
    ("6e-8", "1e-8", "8e-8", "6e-7"),
    ("1e-8", "1e-9", "4e-8", "1e-7"),
]
PROFILE = (99, 99, 94)
OUTPUT = HERE / "summary.json"
PIN = "7a846cbddf11b14138478a676cceca3058b14cd5427f114b80346330330d36be"


def exact(path, pin):
    raw = path.read_bytes()
    require(sha256(raw).hexdigest() == pin, "altered source: " + path.name)
    return json.loads(raw)


def enclose(box, digits=65):
    unit = 10**digits

    def dec(n):
        a, b = divmod(abs(n), unit)
        return ("-" if n < 0 else "") + str(a) + "." + str(b).zfill(digits)

    return [dec(math.floor(unit * box.lo)), dec(math.ceil(unit * box.hi))]


def neighbors(interval):
    """Certify the denominator cutoff using consecutive fractions."""
    k = math.floor(interval.lo)
    a, b, c, d = k, 1, k + 1, 1
    while True:
        mid = Q(a + c, b + d)
        if mid < interval.lo:
            s = math.ceil((interval.lo * b - a) / (c - interval.lo * d)) - 1
            a += s * c
            b += s * d
        elif mid > interval.hi:
            s = math.ceil((c - interval.hi * d) / (interval.hi * b - a)) - 1
            c += s * a
            d += s * b
        else:
            break
    require(
        b * c - a * d == 1 and Q(a, b) < interval.lo <= interval.hi < Q(c, d), "rational gap"
    )
    return dict(left=[a, b], right=[c, d], excluded_outer_through=b + d - 1)


def membership(case, row, orig, coeff, j):
    a, b, p, lo, hi = case[:5]
    q, c, *z = [Q(x, 1 << 202) for x in row["center"]]
    require((row["a"], row["b"]) == (a, b), "mass order")
    old = row["profile"]
    require(all(x > y for x, y in zip(PROFILE, old, strict=True)), "not nested")
    r, t, d = [Q(2) ** -k for k in PROFILE]
    require(Q(lo) < c - t and c + t < Q(hi), "outside mass domain")
    require(
        (p < q - d <= q + d < p + 1 and c == 6 - a - b) if j == 1 else q == p + j // 2,
        "wrong slice",
    )
    for sense, (zbase, dq, dc) in enumerate(coeff):
        for k in AXES:
            diff = zbase[k] + dq[k] * (q - p) + dc[k] * (c - (6 - a - b)) - z[k + sense * 4]
            require(
                abs(diff) + r + abs(dc[k]) * t + abs(dq[k]) * d < Q(orig[k]),
                "local root outside old tube",
            )
            require(Q(orig[k]) <= Q(case[-1][k]), "changed broad fit")


def local(case, row, orig, coeff, j, raw, expected):
    membership(case, row, orig, coeff, j)
    a, b = case[:2]
    q, c, *_ = [Q(x, 1 << 202) for x in row["center"]]
    t, d = [Q(2) ** -k for k in PROFILE[1:]]
    sides, g, dc, dq, m, rho = boxpair(row, PROFILE, raw)
    require(g.abs_upper() + dq.abs_upper() * d < dc.lo * t, "graph escapes")
    require(
        c - t < m.lo <= m.hi < c + t and q - d < rho.lo <= rho.hi < q + d, "root not bracketed"
    )
    verify_q = B(*expected["crossing_ratio_at_center_mass"])
    verify_c = B(*expected["crossing_mass_at_center_ratio"])
    require(rho.overlaps(verify_q) and m.overlaps(verify_c), "primary disagreement")
    left, right = [v[0] for v in sides]
    ac, ar = right[3] - left[3], right[4] - left[4]
    require(g.abs_upper() + ar.abs_upper() * d < ac.lo * t, "action graph escapes")
    require((B(q) - g / ar).overlaps(rho) and (B(c) - g / ac).overlaps(m), "action mismatch")
    use_q = j == 1
    shared = (left[0] + (left[2] * (rho - q) if use_q else left[1] * (m - c))).sqrt()
    require(
        shared.lo > 0 and shared.overlaps(B(*expected["period_per_outer_revolution"])),
        "clock discrepancy",
    )
    result = dict(
        fixed_parameter="c" if use_q else "q",
        fixed_value=str(c if use_q else q),
        other_parameter=enclose(rho if use_q else m),
        clock=enclose(shared, 37),
        squared_mass_derivative=enclose(dc, 30),
        squared_ratio_derivative=enclose(dq, 30),
        action_mass_derivative=enclose(ac, 30),
        action_ratio_derivative=enclose(ar, 30),
        slope=enclose(-dq / dc, 15),
        row_upper_millionths=math.ceil(10**6 * max(t[1] for t in sides)),
    )
    if use_q:
        result.update(neighbors(rho))
        for key in ["left", "right"]:
            P, N = result[key]
            delta = Q(P, N) - q
            require(abs(delta) < d, "rational outside local box")
            # Use transversality when the direct gap enclosure can still contain zero.
            require((Q(P, N) < rho.lo) if key == "left" else (Q(P, N) > rho.hi), "order")
    return result


def study(rows=None):
    primary = exact(SOURCE, SOURCE_SHA)
    reference = exact(OLD / "results.json", REFERENCE_SHA)
    exact(HERE.parent / "asymmetric/receipts.json", ANCHOR_SHA)
    allwide, alllocal = [], []
    results = []
    for index, (case, orig, group, table) in enumerate(
        zip(CASES, ORIGINAL, primary, reference["studies"], strict=True)
    ):
        a, b = case[:2]
        coeff = [fit(case, group, s) for s in (1, -1)]
        scores = []
        for sign, co in zip((1, -1), coeff, strict=True):
            for x in range(case[5]):
                for y in range(case[6]):
                    box = cell(case, co, x, y)
                    data = (
                        integrate(a, b, sign, box)
                        if rows is None
                        else rows["wide"][len(allwide)]
                    )
                    eta = check(case, co, box, sign, data)
                    require(eta < 1, "wide inclusion")
                    scores.append(eta)
                    allwide.append(data)
        targets = []
        for j, row in enumerate(group["local"]):
            raw = (
                [compute(a, b, sign, row["center"], PROFILE) for sign in (1, -1)]
                if rows is None
                else rows["local"][len(alllocal)]
            )
            targets.append(local(case, row, orig, coeff, j, raw, table["local"][j]))
            alllocal.append(raw)
        results.append(
            dict(
                inner=[a, b],
                range=[case[2], case[2] + 1],
                third=list(case[3:5]),
                oriented_cells=len(scores),
                max_row_millionths=math.ceil(max(scores) * 10**6),
                crossings=targets,
            )
        )
    receipt = dict(wide=allwide, local=alllocal)
    if rows is not None:
        require(receipt == rows, "altered table length")
    return results, receipt


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--integrate", action="store_true")
    args = p.parse_args()
    records = exact(RECORD, PIN)
    result, receipt = study(None if args.integrate else records)
    require(receipt == records, "reintegrated bytes differ")
    require(result == json.loads(OUTPUT.read_bytes()), "summary mismatch")
    print("Fresh independent check." if args.integrate else "Stored flow bounds assumed.")
    for row in result:
        print(row["inner"], row["oriented_cells"], row["max_row_millionths"])
        for box in row["crossings"]:
            print(
                box["fixed_parameter"],
                box["fixed_value"],
                box["other_parameter"][0][:21],
                box.get("excluded_outer_through", ""),
            )


if __name__ == "__main__":
    main()
