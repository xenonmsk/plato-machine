"""Predict local period drift from one Euler seed, before shooting."""

import argparse
import json
import math
from pathlib import Path

from action import backend, parameters
from finite import parse, require


def forecast(seed, m, ell):
    _, _, seeds = backend()
    require(
        3 <= m <= seeds.MAX_NODES and 0 < ell < m and math.gcd(m, ell) == 1,
        "Use a supported node count and a reduced phase fraction",
    )
    u, z, t = seeds._read(seed)
    mode, diagnostics = seeds._prepare(u, z, t, 1)
    if mode is None:
        raise ValueError(", ".join(diagnostics["reasons"]))
    radius = mode.radius(m, ell)
    period = t * (2.5 - 3 * (u * u + z * z)) ** 1.5
    params = parameters(u, z, mode.v, mode.theta, mode.beta, period)
    detuning = math.pi * ell / m - mode.theta
    drift = params["coefficient"] * detuning**2
    return dict(
        status="numerical_prediction",
        seed=seed,
        m=m,
        ell=ell,
        parent_T_star=period,
        parameters=params,
        detuning=detuning,
        expected_mean_offset_squared=params["mode_xy"] ** 2 * radius**2 / 2,
        expected_relative_shift=drift,
        expected_T_star=m * period * (1 + drift),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path, help="One Euler start per line in JSON")
    parser.add_argument("m", type=int)
    parser.add_argument("ell", type=int)
    parser.add_argument("--id", help="Select exactly one start by ID")
    args = parser.parse_args()
    try:
        seeds = [parse(line) for line in args.path.read_text().splitlines() if line.strip()]
        require(all(isinstance(s, dict) for s in seeds), "One object per line")
        if args.id is not None:
            seeds = [s for s in seeds if "id" in s and str(s["id"]) == args.id]
        require(len(seeds) == 1, "Select exactly one Euler start")
        print(json.dumps(forecast(seeds[0], args.m, args.ell), indent=2, allow_nan=False))
    except (ArithmeticError, OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
