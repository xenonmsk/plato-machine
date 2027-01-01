"""One prospective trial for the 8,12,15 release. Use a new output directory."""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import resource
import time
from decimal import Decimal as D
from decimal import localcontext
from fractions import Fraction as Q
from pathlib import Path

from transfer import CREDIT, HERE, MASS, ROOT, digest, prediction, proof, read, require

ARMS = ("ordinary", "axis")
CAP = 105


def numerical():
    # The existing CLI is pinned for S2. Load a private module instance
    # so this experiment changes neither its input files nor other users.
    src = HERE.parent / "returns/numerical/s2shoot.py"
    spec = importlib.util.spec_from_file_location("independent_mass_runner", src)
    api = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(api)
    api.MASSES = tuple(map(str, MASS))
    return api


def cpu():
    s = resource.getrusage(resource.RUSAGE_CHILDREN)
    return s.ru_utime + s.ru_stime + time.process_time()


def midpoint(x):
    return float(sum(map(Q, x)) / 2)


def ordinary(q, api):
    data = read(ROOT)["arithmetic"]
    x0, y0 = [midpoint(data["root_box"][k]) for k in ("x", "y")]
    T = midpoint(data["T_star"])
    for i in range(8):
        t = math.pi * (i + 0.5) / 4
        x, y = D(str(x0 + 0.005 * math.cos(t))), D(str(y0 + 0.005 * math.sin(t)))
        e = api.binding(x, y)
        yield dict(x=str(x), y=str(y), T=str(q * D(str(T)) / (e * e.sqrt())))


def write(name, d):
    with name.open("x") as f:
        print(json.dumps(d, default=str, indent=2, allow_nan=False), file=f)


def eligible(z, api, plan, target):
    # Classify without reading the child's mean period or second brake.
    q = target["q"]
    box = read(ROOT)["arithmetic"]["root_box"]
    disp = [float(t) - midpoint(box[k]) for k, t in zip(("x", "y"), z[:2], strict=True)]
    u, v = [
        sum(sum(lohi) * d / (2 * plan["scale"]) for lohi, d in zip(row, disp, strict=True))
        for row in plan["inverse_chart"]
    ]
    r = sum(target["radius"]) / (2 * target["scale"])
    if not (abs(u) < 0.65 * r and 0.55 * r < abs(v) < 1.45 * r):
        return None
    obs = api.inspect(z, q, profile="middle")
    return (
        math.hypot(u, abs(v) - r) / r
        if obs["word"] == plan["parent"]["word"] * (q // 2)
        else None
    )


def run(arm, label, out):
    out.mkdir()
    now = cpu()
    wall = time.monotonic()
    api = numerical()
    plan = read(HERE / "plan.json")
    target = plan[label]
    if arm == "axis":
        require(prediction() == plan, "different parent forecast")
        trials = target["seeds"]
    else:
        trials = list(ordinary(target["q"], api))
    setup = cpu() - now
    selected = None
    for i, guess in enumerate(trials):
        if cpu() - now >= CAP:
            break
        trace = []
        row = dict(seed=guess, index=i, history=trace)
        try:
            z = tuple(D(guess[t]) for t in ("x", "y", "T"))
            m = api.stage(z, "float", 16, "2e-8", trace)
            z = api.stage(m, "middle", 8, "1e-14", trace)
            row["z"] = z
            dist = eligible(z, api, plan, target)
            row["distance"] = dist
            if dist is not None and (selected is None or dist < selected[2]):
                selected = i, z, dist
        except (ValueError, ArithmeticError) as exc:
            row["unresolved"] = str(exc)
        row["cpu"] = cpu() - now
        write(out / f"{i}.json", row)
    search = cpu() - now - setup
    status = "no eligible launch"
    if selected is not None:
        status = "censored"
        if cpu() - now < CAP:
            try:
                refined = []
                x, y, T = api.stage(selected[1], "wide", 8, "1e-42", refined)
                write(out / "refine.json", refined)
                write(out / "launch.json", dict(x=x, y=y, T=T, masses=list(api.MASSES), G=1))
                if cpu() - now < CAP:
                    p = proof.prove(out / "launch.json", "exact", 138, 0, "all")
                    write(out / "proof.json", p)
                    status = "included"
            except (ValueError, ArithmeticError) as exc:
                status = "inconclusive: " + str(exc)
    elapsed = cpu() - now
    log = dict(
        arm=arm,
        trial=label,
        plan=digest(HERE / "plan.json"),
        budget=CAP,
        setup=setup,
        search=search,
        refine_and_verify=elapsed - setup - search,
        cpu=elapsed,
        wall=time.monotonic() - wall,
        within_budget=elapsed <= CAP,
        status=status,
        selected=None if selected is None else selected[0],
        credit=CREDIT,
    )
    write(out / "summary.json", log)
    print(json.dumps(log))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("arm", choices=ARMS)
    parser.add_argument("trial", choices=("primary", "secondary"))
    parser.add_argument("output", type=Path)
    opt = parser.parse_args()
    with localcontext() as ctx:
        ctx.prec = 100
        run(opt.arm, opt.trial, opt.output)
