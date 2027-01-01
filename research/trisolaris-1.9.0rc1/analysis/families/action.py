"""Conditional period model on the central graph of an Euler parent.

Numerical only. No output here enters a proof or decides acceptance.
"""

import math
import statistics
import sys
from collections import defaultdict

from finite import ROOT, midpoint, require, sign


def area(v, u, z):
    """Pull back d(alpha) on the ordered directions Re v and -Im v."""

    def momenta(t):
        a, b, h, k = t
        # At (-1,1,u,z) the second velocity components equal u,z.
        # w'=k-3z(a+b) follows from the zero angular momentum condition.
        x = (1.25 * (a - b) - 3 * u * h - 3 * z * (2 * k - 3 * z * (a + b))) / (3 * u)
        return 2 * h + x, h + 2 * x

    p, m = [c.real for c in v], [-c.imag for c in v]
    dp, dm = momenta(p), momenta(m)
    return sum(dp[j] * m[j] - dm[j] * p[j] for j in range(2))


def backend():
    sys.path.insert(0, str(ROOT / "src"))
    try:
        import numpy as np

        from trisolaris import _predictor, seeds
    finally:
        sys.path.pop(0)
    return np, _predictor, seeds


def model(parent, info, diagnostic):
    # The two modes use different amplitude units and must be paired with
    # their own rotation coefficients. The base action is gauge invariant.
    np, _predictor, seeds = backend()
    period, seed = info
    u, z, t = [float(seed[k]) for k in ("vx", "vy", "T")]
    e = 2.5 - 3 * (u * u + z * z)
    if parent == 1:
        theta, beta, v = _predictor.THETA, _predictor.BETA, 2 * _predictor.Z
        angular_gap = None
    else:
        theta, beta = diagnostic
        launch = seeds._Seed(np.array([-1.0, 1.0, u, z]), -e, t / 4, 1, True)
        y, words = launch.flights(launch.base[None, :])
        require(words[0, 0] == words[0, 1], "Parent branches differ")
        _, _, observed, v = seeds._centre(y[0], {})
        angular_gap = abs(observed - theta)
        require(angular_gap < 1e-6, "Parent mode changed")
    return dict(
        parent=parent,
        angle_repeat_gap=angular_gap,
        **parameters(u, z, v, theta, beta, midpoint(period)),
    )


def parameters(u, z, v, theta, beta, period):
    e = 2.5 - 3 * (u * u + z * z)
    v = list(map(complex, v))
    sigma = area(v, u, z)
    g = abs(0.75 * (v[0] + v[1]))
    require(
        e > 0 and math.isfinite(sigma * beta * g) and sigma * beta * g != 0, "Degenerate model"
    )
    C = -math.sqrt(e) * sigma / (4 * beta * period)
    return dict(
        theta=theta,
        beta=beta,
        sigma=sigma,
        mode_xy=g,
        coefficient=C,
        offset_coefficient=C * (2 * beta / g**2) ** 2,
        mode=[[x.real, x.imag] for x in v],
    )


def evaluate(row, params):
    d = math.pi * row.ell / row.m - params["theta"]
    require(d / params["beta"] > 0, "Detuning and twist disagree")
    estimate = params["coefficient"] * d * d
    actual = midpoint(row.shift)
    require(sign(row.shift), "Unresolved sign")
    offset = midpoint(row.offset)
    predicted_offset = params["mode_xy"] ** 2 * d / (2 * params["beta"])
    return dict(
        id=row.name,
        parent=row.parent,
        ell=row.ell,
        m=row.m,
        branch=row.branch,
        detuning=d,
        offset=offset,
        expected_offset=predicted_offset,
        relative_shift=actual,
        expected_shift=estimate,
        relative_model_error=abs(estimate / actual - 1),
        shift_ratio=actual / estimate,
        sign_correct=(actual * estimate > 0),
        negative_twist_sign_correct=actual * params["beta"] < 0,
        predicted_period=midpoint(row.base_period) * row.m * (1 + estimate),
    )


def performance(rows):
    values = [r["relative_model_error"] for r in rows]
    clusters = defaultdict(list)
    for r in rows:
        clusters[r["parent"]].append(r["relative_model_error"])
    return dict(
        rows=len(rows),
        parents=len(clusters),
        correct_sign=sum(r["sign_correct"] for r in rows),
        negative_twist_sign_only=sum(r["negative_twist_sign_correct"] for r in rows),
        median_relative_error_on_shift=statistics.median(values),
        median_of_parent_medians=statistics.median(
            statistics.median(g) for g in clusters.values()
        ),
        error_below_10_percent=sum(v < 0.1 for v in values),
        worst_relative_error_on_shift=max(values),
        worst=rows[values.index(max(values))]["id"],
    )


def run(records, extra, parents, modes):
    params = {p: model(p, v, modes.get(p)) for p, v in sorted(parents.items())}
    sample = [evaluate(r, params[r.parent]) for r in records]
    control = [evaluate(r, params[r.parent]) for r in extra]
    angle_inversions = []
    slope = []
    for p in params:
        groups = defaultdict(list)
        for row in sample:
            if row["parent"] == p:
                groups[abs(row["detuning"])].append(abs(row["relative_shift"]))
        g = sorted((d, statistics.mean(vals)) for d, vals in groups.items())
        if len(g) > 1:
            (x, u), (y, v) = g[:2]
            slope.append(
                dict(
                    parent=p,
                    nearest_two_log_slope=math.log(v / u) / math.log(y / x),
                    fractions=len(g),
                )
            )
            if not all(a[1] < b[1] for a, b in zip(g, g[1:])):
                angle_inversions.append(p)
    stats = dict(
        legacy=performance([v for v in sample if v["parent"] == 1]),
        atlas=performance([v for v in sample if v["parent"] != 1]),
        extra_pair=performance(control),
        nearest_slopes=slope,
        detuning_order_exceptions=angle_inversions,
    )
    return list(params.values()), sample + control, stats
