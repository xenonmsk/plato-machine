"""Interval test on an uncorrected S2 launch. No root search."""

import argparse
import hashlib
import json
import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "analysis/returns/bounds"))
from clock import Box, enclose, energy, inner, intersect, kinetic, require, sign  # noqa: E402
from prove import dyadic, inspect  # noqa: E402
from rational import dynamics  # noqa: E402
from tube import unique, window  # noqa: E402

PARENT = HERE.parent / "normal_form/roots/S2.json"
PLAN = ROOT / "analysis/paired/plan.json"
M = (Q(1), Q("0.7886"), Q("0.4065"))
S = 1 << 164
CASES = (10, 8, 3)
PLAN_SHA = "0b0f34532d755e3d01f99d5adb1916ebf3e7a65d1482251a0d509d5a36cdce27"
PROTOCOL_SHA = "ed8fbd1c44fb83e446676debf8494f3dbc1fad750b2298809037eb1ce3493e40"
MANIFEST_SHA = "e73d763d714ef8c582910707ed2452e752ba7a1ee2475c31c32817e00f493847"
CREDIT = "Plato machine · Research direction by Konstantin Maltsev. Mathematics, software and internal checks by AI agents."
BINARY = HERE / "build/flight"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    return json.loads(p.read_bytes(), object_pairs_hook=unique)


def inputs(q):
    require(type(q) is int and q in CASES, "case outside first-pass protocol")
    require(
        sha(PLAN) == PLAN_SHA and sha(HERE / "protocol.md") == PROTOCOL_SHA,
        "changed first-pass protocol",
    )
    plan = read(PLAN)
    require(plan["inputs"][PARENT.relative_to(ROOT).as_posix()] == sha(PARENT), "parent hash")
    require(tuple(map(Q, plan["masses"])) == M and plan["energy"] == -1, "convention")
    (case,) = [a for a in plan["cases"] if a["q"] == q]
    require(case["chi"] == (2 if q % 2 else 1), "clock")
    n = case["chi"] * q // 2
    p = Box(*read(PARENT)["arithmetic"]["T_star"]) / 2
    m = Box(*[Q(w, case["scale"]) for w in case["model"]])
    x, y = [Q(case["axis"][0][k]) for k in ("x", "y")]
    xx, yy = round(x * S), round(y * S)
    r = (S >> 90) + 1
    masses = list(map(Box, M))
    e, _ = energy(Box(Q(xx - r, S), Q(xx + r, S)), Box(Q(yy - r, S), Q(yy + r, S)), masses)
    h = (p + Box(-2 * m.abs_upper(), 2 * m.abs_upper())) * n / (e * e.sqrt())
    t = round((h.lo + h.hi) * S / 2)
    dt = math.ceil(max(t - h.lo * S, h.hi * S - t))
    return [xx, yy, t, r, dt], n, p, m


def launch(q, profile):
    a, _, _, _ = inputs(q)
    job = subprocess.run(
        [BINARY, str(profile), *map(str, a)], text=True, capture_output=True, timeout=300
    )
    require(job.returncode in (0, 2), "native worker failed")
    if job.returncode:
        return dict(profile=profile, unresolved=job.stderr.strip())
    return dict(profile=profile, raw=job.stdout)


def parse_native(raw):
    require(isinstance(raw, str), "expected text")
    lines = raw.splitlines()
    require(len(lines) == 91 and len(lines[0].split()) == 2, "malformed endpoint")
    num, *rows = lines
    require(
        num.startswith("steps ")
        and 0 < int(num.split()[1]) <= 100000
        and rows[-1] == "success",
        "incomplete flight",
    )
    balls = {}
    for line in rows[:-1]:
        key, m, e, r, f = line.split()
        value, width = dyadic(m, e), dyadic(r, f)
        require(key not in balls and width >= 0, "bad dyadic")
        balls[key] = Box(value - width, value + width)
    names = {"x", "y", "half", "r", "dt", "distance", "mass1", "mass2", "mass3"}
    names.update(f"{s}{j}" for s in "qsva" for j in range(4))
    names.update(f"U{i}{j}" for i in range(8) for j in range(8))
    require(set(balls) == names and balls["distance"].lo > 0, "bad inventory or clearance")
    return int(num.split()[1]), balls


def audit(q, raw):
    args, n, p, m = inputs(q)
    steps, b = parse_native(raw)
    for name, num in zip(("x", "y", "half", "r", "dt"), args, strict=True):
        require(b[name].lo == b[name].hi == Q(num, S), "changed launch")
    require(all(b[f"mass{i}"].contains(v) for i, v in enumerate(M, 1)), "mass mismatch")
    center = [b[a] for a in ("x", "y", "half")]
    radii = [b[a].lo for a in ("r", "r", "dt")]

    def vect(k):
        return [b[k + str(i)] for i in range(4)]

    U = [[b[f"U{i}{j}"] for j in range(8)] for i in range(8)]
    masses = list(map(Box, M))
    args = (center, radii, masses, vect("q"), vect("v"), vect("a"), U)
    rest = window(*args)
    event = turning(
        center, radii, masses, vect("q"), vect("v"), vect("a"), U, vect("s"), p, n, m
    )
    if event.get("unique") and event["kinetic"][0] > 0:
        require(rest["outcome"] != "unique_rest", "contradictory rest and kinetic bounds")
    return dict(
        q=q,
        steps=steps,
        rest=rest,
        grid=S,
        launch_grid=[int(t.lo * S) for t in center],
        radii_grid=[int(h * S) for h in radii],
        scale=GRID,
        section=event,
        minimum_distance_floor=math.floor(b["distance"].lo * GRID),
    )


GRID = 10**28


def span(z):
    return [math.floor(z.lo * GRID), math.ceil(z.hi * GRID)]


def pair_norms(vector):
    x, y, u, v = vector
    return [(X.square() + Y.square()).sqrt() for X, Y in ((x, y), (u, v), (x - u, y - v))]


def extension(q0, v0, e, dt):
    """Short analytical bootstrap. No dependence on a predicted period shift."""
    a, b, c = M
    h, d = Q(1, 16), Q(1, 3)
    # The third body contributes twice to a relative acceleration.
    acc = (sum(M) + max(M)) / (d * d)
    before = min(z.lo for z in pair_norms(q0))
    v = max(z.hi for z in pair_norms(v0))
    distance = before - v * h - acc * h * h / 2
    roof = (a * b + a * c + b * c) * (v + acc * h) ** 2 / (2 * sum(M))
    if not (distance > d and roof < e.lo and dt < h):
        return None
    return dict(
        half_width=str(h),
        pair_distance_floor=math.floor(distance * GRID),
        kinetic_ceiling=math.ceil(roof * GRID),
        dilation_rate_ceiling=math.ceil((roof - e.lo) * GRID),
    )


def turning(center, radii, masses, qf, vc, accel, U, sc, parent, n, model):
    """Bracket a dilation zero without requiring zero terminal velocity."""
    x, y, t = center
    a, b, dt = radii
    e, _ = energy(x + Box(-a, a), y + Box(-b, b), masses)
    factor = enclose(e * e.sqrt())
    lead = (parent + Box(-2 * model.abs_upper(), 2 * model.abs_upper())) * n
    # Recompute coverage with the original energy interval before any rounding.
    covered = lead / (e * e.sqrt())
    require(t.lo - dt <= covered.lo <= covered.hi <= t.lo + dt, "time window cropped")
    g, _ = kinetic(masses)
    ec, _ = energy(x, y, masses)
    potential, force = dynamics(sc, masses)
    require((potential - inner(vc, g, vc) / 2).overlaps(ec), "terminal energy")
    require(inner([-sc[1], sc[0], -sc[3], sc[2]], g, vc).contains(0), "angular momentum")
    require(all(z.overlaps(w) for z, w in zip(force, accel, strict=True)), "acceleration")
    spread = [
        abs(a) * (row[0] + row[2]).abs_upper() + abs(b) * (row[1] + row[3]).abs_upper()
        for row in U
    ]
    q0 = [intersect(v + Box(-w, w), z) for v, w, z in zip(sc, spread[:4], qf, strict=True)]
    v0 = [v + Box(-w, w) for v, w in zip(vc, spread[4:], strict=True)]
    dilation = enclose(inner(q0, g, v0))
    velocity = [v + z * Box(-dt, dt) for v, z in zip(v0, accel, strict=True)]
    kinetic_box = enclose(inner(velocity, g, velocity) / 2)
    rate = kinetic_box - e
    if rate.hi >= 0:
        return dict(unique=False, reason="slope not separated")
    event = enclose(-dilation / rate)
    if event.abs_upper() >= dt:
        return dict(unique=False, reason="root not bracketed")
    # At D=0 the normalized clock equals the normalized action primitive.
    direct = enclose((t + event) * factor / n - parent)
    # In unit-base time d/dt [sqrt(e)(et+D)] = sqrt(e) K. Account for
    # uncertainty in the shape at central time before integrating d/dt.
    center_clock = enclose((t * e + dilation) * e.sqrt() / n - parent)
    correction = enclose(e.sqrt() * event * kinetic_box / n)
    combined = intersect(direct, center_clock + correction)
    require(combined.abs_upper() <= 2 * model.abs_upper(), "event outside normalized time band")
    bounds = extension(q0, v0, e, dt)
    if bounds:
        wide = (parent + Box(-Q(1, 32), Q(1, 32))) * n / (e * e.sqrt())
        h = Q(bounds["half_width"])
        require(t.lo - h <= wide.lo <= wide.hi <= t.lo + h, "wide clock uncovered")
        bounds["normalized_mean_half_width"] = "1/32"
    x1, y1, x2, y2 = qf
    dx, dy = x2 - x1, y2 - y1
    den = (dx.square() + dy.square()) * 2
    require(den.lo > 0, "base orientation unresolved")
    X = -(dx * (x1 + x2) + dy * (y1 + y2)) / den
    Y = (dy * (x1 + x2) - dx * (y1 + y2)) * (-1) ** n / den
    require(
        (X - Q("0.118347823")).abs_upper() < Q(1, 64)
        and (Y - Q("0.208817553")).abs_upper() < Q(1, 64),
        "outside marker patch",
    )
    return dict(
        unique=True,
        reflected_shape=[span(X), span(Y)],
        dilation_at_center=span(dilation),
        dilation_rate=span(rate),
        kinetic=span(kinetic_box),
        binding=span(e),
        event_offset=span(event),
        model=span(model),
        central_action_shift=span(center_clock),
        action_correction=span(correction),
        normalized_mark_shift=span(combined),
        mark_sign=sign(combined),
        model_sign=sign(model),
        extension=bounds,
    )


def report(q, items):
    require(isinstance(items, list) and len(items) in (1, 2), "bad profiles")
    for profile, item in enumerate(items):
        require(
            type(item.get("profile")) is int and item["profile"] == profile,
            "unexpected profile",
        )
        if "raw" in item:
            require(
                profile == len(items) - 1 and set(item) == {"raw", "profile"}, "invalid retry"
            )
            return dict(profile=profile, **audit(q, item["raw"]))
        require(
            set(item) == {"unresolved", "profile"}
            and item["unresolved"].startswith("unresolved:"),
            "invalid failure",
        )
    require(len(items) == 2, "missing retry")
    return dict(q=q, rest={"outcome": "unresolved"}, reason=items[-1]["unresolved"])


def evaluate(q, integrate=False):
    if integrate:
        binary = sha(BINARY)
        items = [launch(q, 0)]
        if "raw" not in items[0]:
            items.append(launch(q, 1))
        require(sha(BINARY) == binary, "worker changed during flight")
    else:
        manifest = HERE / "examples/pre-search.sha256"
        require(sha(manifest) == MANIFEST_SHA, "manifest changed")
        paths = {line.split()[1]: line.split()[0] for line in manifest.read_text().splitlines()}
        path = HERE / "examples" / f"raw{q}.json"
        body = path.read_bytes()
        require(
            hashlib.sha256(body).hexdigest() == paths[path.name], "first flight record changed"
        )
        items = json.loads(body, object_pairs_hook=unique)
    return items, report(q, items)


def run(qs, integrate=False):
    archive = inspect(HERE.parent / "arb_mass/examples/inputs/S2.json", read(PARENT))
    require(
        archive["least_labelled_period"] is True
        and tuple(map(Q, archive["release"]["masses"])) == M,
        "parent domain",
    )
    rows = []
    for q in qs:
        items, answer = evaluate(q, integrate)
        rows.append(dict(q=q, attempts=items, answer=answer))
    return dict(
        format="trisolaris.first-pass.v1",
        credit=CREDIT,
        plan_sha256=PLAN_SHA,
        protocol_sha256=PROTOCOL_SHA,
        native_sha256=sha(BINARY) if integrate else None,
        scope="Terminal shooting boxes only. The enclosed section crossing is not a brake period.",
        rows=rows,
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    cli.add_argument(
        "--q", type=int, choices=CASES, help="Use one of the three preregistered inputs"
    )
    cli.add_argument(
        "--integrate",
        action="store_true",
        help="Repeat the uncorrected flow using the compiled worker",
    )
    cli.add_argument("-o", type=Path, help="Write a new full report")
    opts = cli.parse_args()
    if opts.o:
        require(not opts.o.exists(), "use a new output path")
    result = run((opts.q,) if opts.q else CASES, opts.integrate)
    if opts.o:
        with opts.o.open("x") as f:
            print(json.dumps(result, indent=2, allow_nan=False), file=f)
    print(
        "Fresh uncorrected integrations."
        if opts.integrate
        else "Assuming the stored flow and derivative enclosures."
    )
    for item in result["rows"]:
        r = item["answer"]
        print("q", item["q"], "rest", r["rest"]["outcome"], "steps", r.get("steps"))
        t = r.get("section", {})
        if t.get("unique"):
            print(
                "D=0 timing shift, not a period",
                t["normalized_mark_shift"],
                "divided by",
                r["scale"],
            )
            print("kinetic energy", t["kinetic"], "divided by", r["scale"])
            if t.get("extension") and t["kinetic"][0] > 0:
                print("No simultaneous rest throughout the wider normalized mean window ±1/32.")


if __name__ == "__main__":
    try:
        main()
    except (
        ArithmeticError,
        ValueError,
        KeyError,
        TypeError,
        OSError,
        subprocess.SubprocessError,
    ) as exc:
        raise SystemExit("First pass unresolved: " + str(exc))
