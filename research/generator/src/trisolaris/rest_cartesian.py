"""A second, binary64 diagnostic for a fixed rest release.

Integrates all twelve labelled Cartesian components with SciPy DOP853.
This module does not use the Taylor integrator or its moving section.
"""

import math

import numpy as np
from scipy.integrate import DOP853


class _Stop(Exception):
    pass


def _largest(pairs):
    return float(np.max(np.hypot(pairs[:, 0], pairs[:, 1])))


def _invariants(z, m):
    q, v = z.reshape(2, 3, 2)
    near = math.inf
    u = 0.0
    for i, j in ((0, 1), (0, 2), (1, 2)):
        d = math.hypot(*(q[j] - q[i]))
        if d <= 1.0e-7:
            raise _Stop("close_approach")
        near = min(near, d)
        u += m[i] * m[j] / d
    e = 0.5 * m @ (v * v).sum(axis=1) - u
    angular = m @ (q[:, 0] * v[:, 1] - q[:, 1] * v[:, 0])
    cm = m @ q / m.sum()
    momentum = m @ v
    if not (
        np.isfinite(cm).all()
        and np.isfinite(momentum).all()
        and math.isfinite(e)
        and math.isfinite(angular)
    ):
        raise _Stop("nonfinite_invariants")
    return float(e), float(angular), cm, momentum, near


def propagate(x, y, period, m):
    """Use the supplied point and physical period without correction or relabelling."""
    z = np.zeros(12)
    z[:6] = [-0.5, 0.0, 0.5, 0.0, x, y]
    if not (
        y > 0
        and period > 0
        and m.shape == (3,)
        and (m > 0).all()
        and math.isfinite(period)
        and np.isfinite(m).all()
        and np.isfinite(z).all()
    ):
        raise ValueError("Invalid release")
    evaluations = 0

    def rhs(t, state):
        nonlocal evaluations
        evaluations += 1
        if evaluations > 300000:
            raise _Stop("evaluation_limit")
        q, v = state.reshape(2, 3, 2)
        rhs = np.zeros((2, 3, 2))
        rhs[0] = v
        for i, j in ((0, 1), (0, 2), (1, 2)):
            d = q[j] - q[i]
            d2 = d @ d
            if not d2 > 1.0e-14:
                raise _Stop("unresolved_distance")
            force = d / (d2 * math.sqrt(d2))
            rhs[1, i] += m[j] * force
            rhs[1, j] -= m[i] * force
        return rhs.ravel()

    try:
        e0, _, cm0, _, clearance = _invariants(z, m)
        unit = math.sqrt(m.sum() / 3)
        flow = DOP853(rhs, 0.0, z, period, rtol=2.5e-14, atol=2.5e-16)
        brake = math.inf
        energy = angular = momentum = centre = peak_speed = 0.0
        while flow.status == "running":
            flow.step()
            if flow.status == "failed":
                raise _Stop("integration_failure")
            if flow.t_old < period / 2 <= flow.t:
                middle = flow.dense_output()(period / 2)
                brake = _largest(middle[6:].reshape(3, 2)) / unit
            if not np.isfinite(flow.y).all():
                raise _Stop("nonfinite_state")
            e, spin, c, p, d = _invariants(flow.y, m)
            clearance = min(clearance, d)
            energy = max(energy, abs(e / e0 - 1))
            angular = max(angular, abs(spin) / unit**3)
            momentum = max(momentum, math.hypot(*p) / unit**3)
            centre = max(centre, math.hypot(*(c - cm0)))
            peak_speed = max(peak_speed, _largest(flow.y[6:].reshape(3, 2)) / unit)
        displacement, velocity = (flow.y - z).reshape(2, 3, 2)
        pos, vel = _largest(displacement), _largest(velocity) / unit
        if not all(
            map(math.isfinite, [brake, pos, vel, energy, angular, momentum, centre, peak_speed])
        ):
            raise _Stop("nonfinite_diagnostics")
    except (_Stop, ArithmeticError) as exc:
        return dict(status="inconclusive", reason=str(exc), evaluations=evaluations)
    reasons = []
    if brake >= 1e-7:
        reasons.append("brake_residual")
    if max(pos, vel) >= 1e-7:
        reasons.append("labelled_return")
    if max(energy, angular, momentum, centre) >= 1e-8:
        reasons.append("conservation")
    if peak_speed <= 1e-5:
        reasons.append("unresolved_motion")
    return dict(
        status="inconclusive" if reasons else "numerical",
        reasons=reasons,
        method="DOP853",
        evaluations=evaluations,
        brake_speed=brake,
        position_return=pos,
        velocity_return=vel,
        sampled_clearance=clearance,
        relative_energy_drift=energy,
        angular_momentum_drift=angular,
        momentum_drift=momentum,
        centre_drift=centre,
    )
