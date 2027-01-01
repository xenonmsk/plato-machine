"""Check that the shooting boxes lie on the analytic transition family."""

import argparse
import json
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

from bounds import check, require
from rouche import approximate, bound, leading

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "anchor"))
import anchor  # noqa:E402
import local  # noqa:E402

CRITICAL = Q(1552, 225)
PROFILE = [
    (840, 907, 177, 600),
    (740, 850, 110, 600),
    (908, 982, 79, 600),
    (720, 722, 184, 600),
    (912, 913, 148, 100),
    (669, 670, 235, 100),
    (873, 874, 240, 100),
    (736, 737, 248, 100),
    (965, 966, 257, 100),
    (912, 913, 260, 100),
    (965, 966, 256, 100),
    (873, 874, 171, 100),
]
CAPS = dict(x_odd=Q(15, 100), x_even=Q(3, 2), y_mean=Q(45, 100), y_osc=Q(5, 100))
# denominator floor, upper beta and contrast, epsilon cap, odd and even radii
BOXES = [
    (217, 1000, 1000, 28, 40, 300),
    (128, 630, 670, 40, 35, 200),
    (64, 340, 500, 55, 32, 150),
    (64, 510, 340, 50, 32, 150),
    (64, 170, 200, 60, 32, 150),
]


def up(q):
    return math.ceil(q * 10**10)


def broad(box):
    p, b, d, e, o, g = box
    return check(Q(1, p), Q(e, 1000), Q(d, 1000), Q(b, 1000), Q(o, 100), Q(g, 100))


def real_match(box, a, b, c, p, n):
    k, beta, d, eps, odd_cap, E = box
    return (
        abs(n) * k <= p
        and 1000 * c <= beta * (a + b + c)
        and 1000 * abs(a - b) <= d * (a + b)
        and (a + b) * n * n * 1000**3 <= eps**3 * (a + b + c) * p * p
        and odd_cap >= 15
        and E >= 150
    )


def covers(params, a, b, cl, ch, pl, ph):
    """c in [cl,ch] and positive q in [pl,ph], without rounded cube roots."""
    low, high, T, R = (Q(x, 1000) for x in params)
    f3l = Q(a + b, a + b + ch)
    f3h = Q(a + b, a + b + cl)
    d = Q(a - b, a + b)
    return (
        0 <= cl <= ch
        and a > b > 0
        and pl <= ph
        and low**3 <= f3l <= f3h <= high**3
        and T**3 * pl >= 1
        and (Q(2627, 1000) - R) ** 3 < d**3 * f3l * pl
        and d**3 * f3h * ph < (Q(2626, 1000) + R) ** 3
    )


def chamber(S, params):
    fl, fh, t, r = params
    require(Q(2626, 1000) ** 2 < CRITICAL < Q(2627, 1000) ** 2, "centre")
    T = Q(t, 1000)
    require(
        0 < r <= 600 and T**3 <= Q(18, 1000) and Q(fh, 1000) * T**2 <= Q(7, 100),
        "uniqueness domain",
    )
    obj = bound(S, fl, fh, t, Q(r, 1000))
    require(obj["rem"] < obj["lower"], "no degree comparison")
    for k, v in zip(("odd", "even", "mean", "wave"), CAPS.values(), strict=True):
        require(obj[k] < v, "no common Fourier box")
    return dict(
        profile=list(params),
        upper={k: up(v) for k, v in obj.items() if k != "lower"},
        boundary_lower=math.floor(obj["lower"] * 10**10),
    )


def check_anchors():
    require(anchor.CAPS == CAPS, "unrecognized radii")
    points = anchor.table()
    probes = anchor.table(True)
    raw = json.loads((anchor.HERE / "local.json").read_bytes())
    local_bounds = local.audit(raw)
    require(
        len(points) == 38 and len(probes) == 16 and len(local_bounds) == 18, "missing input"
    )
    for row in points + probes + local_bounds:
        require(all(Q(row[k]) < v for k, v in CAPS.items()), "anchor rounding")
    for j, study in enumerate(json.loads(local.REPORT.read_bytes())["studies"]):
        a, b = study["inner_masses"]
        cl, ch = map(Q, study["third_mass"])
        pl, ph = study["q_range"]
        require(covers(PROFILE[j], a, b, cl, ch, pl, ph), "rectangle escapes disk")
    matched = []
    for r in points + probes:
        a, b, c, p, n = [r[k] for k in ("a", "b", "c", "p", "n")]
        q = Q(p, abs(n))
        sectors = [i for i, m in enumerate(PROFILE) if covers(m, a, b, c, c, q, q)]
        boxes = [j for j, m in enumerate(BOXES) if real_match(m, a, b, c, p, n)]
        require(boxes or sectors, "uncovered flight")
        matched.append(dict(abc=[a, b, c], p=p, n=n, disks=sectors, boxes=boxes))
    require(all(m["disks"] for m in matched[-18:]), "unidentified trial")
    return matched


def cauchy(disks, studies):
    """Logarithmic derivatives on the actual q,c rectangles, by Cauchy."""
    out = []
    for bounds, study in zip(disks[:3], studies, strict=True):
        low_f, h, T, R = (Q(y, 1000) for y in bounds["profile"])
        a, b = study["inner_masses"]
        q, Qmax = study["q_range"]
        c0, c1 = map(Q, study["third_mass"])
        fmin3 = Q(a + b, a + b + c1)
        fmax3 = Q(a + b, a + b + c0)
        d = Q(a - b, a + b)
        z0 = Q(260, 100)
        z1 = Q(265, 100)
        step = Q(1, 50)
        require(z0**3 < q * fmin3 * d**3 and d**3 * fmax3 * Qmax < z1**3, "contrast range")
        require(
            T**3 * q > (1 + step) ** 3
            and (low_f / (1 - step)) ** 3 < fmin3
            and (h / (1 + step)) ** 3 > fmax3,
            "outside complex disk",
        )
        require(
            max(Q(2627, 1000) - z0, z1 - Q(2626, 1000)) + z1 * step / (1 - step) < R, "z disk"
        )
        slope = 2 * (1 - d**2) * Q(225, 256) * z0**2
        error = Q(bounds["upper"]["rem"], 10**10) / step
        require(slope > error, "Cauchy comparison")
        left, middle, right = study["local"]
        masses = []
        for j, side in enumerate((left, right)):
            lo, hi = map(Q, side["crossing_mass_at_center_ratio"])
            require(
                side["fixed_parameter"] == "q"
                and Q(side["q_center"]) == q + j
                and c0 < lo <= hi < c1,
                "missing endpoint zero",
            )
            masses.append(side["crossing_mass_at_center_ratio"])
        require(
            middle["fixed_parameter"] == "c"
            and Q(masses[0][1]) < Q(middle["c_center"]) < Q(masses[1][0]),
            "unmatched central mass",
        )
        out.append(
            dict(
                inner=[a, b],
                ratio=[q, Qmax],
                derivative_error_upper=up(error),
                log_derivative_margin_lower=math.floor((slope - error) * 10**10),
                endpoint_masses=masses,
            )
        )
    return out


def replay():
    rows = check(Q(18, 1000), Q(7, 100), Q(1), Q(1), Q(15, 100), Q(3, 2), we=Q(2))[4:]
    require(max(rows) < 1, "uniqueness")
    broad_rows = [broad(x) for x in BOXES]
    require(all(max(x) < 1 for x in broad_rows), "real box")
    matched = check_anchors()
    S = approximate()
    leading(S)
    disks = [chamber(S, profile) for profile in PROFILE]
    return dict(
        scale=10**10,
        curves=cauchy(disks, json.loads(local.REPORT.read_bytes())["studies"]),
        derivative_upper=list(map(up, rows)),
        boxes_upper=[list(map(up, r)) for r in broad_rows],
        disks=disks,
        points=matched,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", type=Path)
    args = parser.parse_args()
    report = replay()
    if args.o:
        with args.o.open("x") as f:
            print(json.dumps(report, indent=2), file=f)
    else:
        require(
            report == json.loads((HERE / "sample/report.json").read_bytes()), "summary mismatch"
        )
    print(
        len(report["points"]),
        "individual trajectories,",
        len(report["disks"]),
        "Rouche domains and 18 oriented local boxes.",
    )
    print("Stored interval inputs assumed. Analytic steps are documented separately.")
