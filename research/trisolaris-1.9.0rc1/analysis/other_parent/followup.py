"""Post-trial verification of one q=8 proposal outside the second-mode window."""

from __future__ import annotations

import argparse
import json
from decimal import Decimal as D
from fractions import Fraction as Q
from pathlib import Path

from refine import archive
from score import lift
from transfer import (
    CREDIT,
    GRID,
    HERE,
    MASS,
    PARAMS,
    B,
    box,
    configure,
    digest,
    events,
    inputs,
    orbit_markers,
    outward,
    prediction,
    proof,
    read,
    require,
)


def event_bounds(receipt, event):
    """Times refer to the supplied forward orbit and its exact retracing."""
    _, _, _, _, _, zeros, _ = events.decode(receipt["event_log"])
    a = receipt["arithmetic"]
    full = events.I(*a["full_period"])
    horizontal = events.I(*a["root_box"]["x"])
    vertical = events.I(*a["root_box"]["y"])
    init = [-horizontal - Q(1, 2), -vertical, -horizontal + Q(1, 2), -vertical] + 4 * [
        events.I(0)
    ]
    _, _, e = events.mass_invariants(init, [events.I(v) for v in MASS])
    factor = e * e.sqrt()
    rows = []
    for sign, part in ((1, zeros), (-1, reversed(zeros))):
        for t, v, z in part:
            label, margin = events.syzygy(z, v)
            clock = t if sign == 1 else full - t
            bounds = events.outward(v * sign)
            lower = events.outward(margin)[0]
            require(lower > 0 and (bounds[0] > 0 or bounds[1] < 0), "event output resolution")
            rows.append(
                dict(
                    time=events.outward(clock),
                    normalized=events.outward(clock * factor),
                    area_rate=bounds,
                    middle=label,
                    label_margin=lower,
                )
            )
    require("".join(str(r["middle"]) for r in rows) == event["word"], "raw event order")
    for i in range(1, len(rows)):
        require(rows[i - 1]["normalized"][1] < rows[i]["normalized"][0], "event time overlap")
    return rows


def audit(folder):
    configure()
    plan = prediction()
    require(plan == read(HERE / "plan.json"), "inputs")
    c = inputs(read(PARAMS))
    point = next(
        r
        for r in archive()["runs"]
        if r["summary"]["trial"] == "secondary" and r["summary"]["arm"] == "axis"
    )["trials"][1]
    history = read(folder / "corrections.json")
    launch = read(folder / "launch.json")
    require(point["index"] == 1 and point["distance"] is None, "wrong trial")
    for i, k in enumerate(("x", "y", "T")):
        require(
            D(history[0][k]) == D(point["z"][i]) and D(history[-1][k]) == D(launch[k]),
            "binding",
        )
    p = proof.inspect(folder / "launch.json", read(folder / "proof.json"))
    require(p["least_labelled_period"] and p["parameters"][5:] == [0, 0], "unresolved root")
    q = 8
    event = orbit_markers(p, q)
    require(event["word"] == plan["parent"]["word"] * q, "different word")
    event["crossings"] = event_bounds(p, event)
    secondary = lift(event, c, plan["secondary"])
    first_f = (c["indices"][0] / 2).acos() / (2 * B.pi())
    first_twist = box(read(PARAMS)["twist"][0]) * c["source_edge"].sqrt()
    detuning = 2 * B.pi() * (B(3) / q - first_f)
    radius = (-detuning / first_twist).sqrt()
    model = -c["e"].sqrt() * detuning**2 / first_twist / 4
    first = lift(event, c, dict(radius=outward(radius, GRID), scale=GRID), mode=1)
    require(first["brake_modes"] == secondary["brake_modes"], "inconsistent modes")
    r = p["arithmetic"]
    # Perform the clock comparison independently of the conditional twist data.
    parent = c["root"]["arithmetic"]["T_star"]
    shift = [Q(r["T_star"][0]) / q - Q(parent[1]), Q(r["T_star"][1]) / q - Q(parent[0])]
    measured = box(shift)
    require(measured < 0, "negative shift unresolved")
    return dict(
        credit=CREDIT,
        scope="Post-trial. The original second-mode selection failed.",
        scale=GRID,
        source=digest(folder / "proof.json"),
        q=q,
        chi=1,
        events=event,
        period=outward(box(r["T_star"]), GRID),
        shift=outward(measured, GRID),
        spectrum=r["spectrum"]["classification"],
        second_mode=secondary,
        first_mode=first,
        retrospective_radius=outward(radius, GRID),
        retrospective_model=outward(model, GRID),
        relative_error_to_measured=outward(abs((measured - model) / measured), GRID),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input", type=Path, nargs="?", default=HERE / "post")
    result = audit(cli.parse_args().input)
    print(json.dumps(result, indent=2))
