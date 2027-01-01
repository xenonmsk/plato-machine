"""Numerical rest-to-rest shooting at the ordered S2 masses. No interval claims."""

from __future__ import annotations

import argparse
import json
import subprocess
from decimal import Decimal as D
from decimal import localcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
MASSES = ("1", "0.7886", "0.4065")
PROFILES = {
    "float": (0, 0.15),
    "middle": (86, 0.157),
    "wide": (208, 0.148),
    "deep": (260, 0.147),
}
CREDIT = (
    "Plato machine (by Konstantin Maltsev). AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2."
)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def number(s):
    x = D(str(s))
    require(x.is_finite() and abs(x) < D("100000"), "unsupported decimal")
    return x


def records(x, y, T, profile, gradient, events, step, max_steps):
    bits, default = PROFILES[profile]
    width = 3 if gradient else 1
    scale = 1 << bits

    def encode(v):
        return f"{round(v * scale):+x}" if bits else str(float(v))

    def decode(s):
        return D(int(s, 16)) / scale if bits else D(s)

    args = list(map(number, (*MASSES, x, y, T)))
    require(args[4] > 0 and args[5] > 0, "require positive y and period")
    args[-1] /= 2
    mode = 2 if events == "precise" else int(bool(events))
    header = [
        str(width),
        str(mode),
        str(default if step is None else step),
        str(int(max_steps)),
    ]
    packet = " ".join([*header, *map(encode, args)]) + "\n"
    run = subprocess.run(
        [HERE / "build" / profile], input=packet, text=True, capture_output=True
    )
    require(run.returncode == 0, run.stderr.strip() or "integration failed")
    result = dict(events=[], profile=profile)
    for line in run.stdout.splitlines():
        label, t, *xyz = line.split()
        if label == "steps":
            result.update(steps=int(t), sampled_distance=D(xyz[0]))
            continue
        require(
            len(xyz) == 8 * width and label in {"a+", "a-", "d+", "d-", "end"},
            "malformed response",
        )
        values = list(map(decode, xyz))
        obs = dict(t=decode(t), state=values[::width])
        if gradient:
            obs["dx"] = values[1::width]
            obs["dy"] = values[2::width]
        if label == "end":
            result.update(obs)
        else:
            result["events"].append(dict(kind=label, **obs))
    require("steps" in result and "state" in result, "missing endpoint")
    return result


def trial(x, y, T, profile="float", gradient=True, events=False, step=None, max_steps=60000):
    """Evaluate at fixed physical T/2. All returned numbers use Decimal.

    Components of state are two positions relative to body 3 in labelled
    order followed by the corresponding velocities. Columns dx and dy
    hold fixed-time derivatives even for sampled D and area crossings.
    """
    with localcontext() as ctx:
        ctx.prec = 100
        return records(x, y, T, profile, gradient, events, step, max_steps)


def sq(v):
    return sum(z * z for z in v)


def force(pair):
    r2 = sq(pair)
    return [v / (r2 * r2.sqrt()) for v in pair]


def acceleration(s):
    a, b, c = map(D, MASSES)
    r, u = s[:2], s[2:4]
    f, g, h = force(r), force(u), force([v - w for v, w in zip(r, u)])
    return [-(a + c) * f[j] - b * (g[j] + h[j]) for j in (0, 1)] + [
        -(b + c) * g[j] - a * (f[j] - h[j]) for j in (0, 1)
    ]


def binding(x, y):
    a, b, c = map(D, MASSES)
    return (
        a * b
        + a * c / ((x + D("0.5")) ** 2 + y * y).sqrt()
        + b * c / ((x - D("0.5")) ** 2 + y * y).sqrt()
    )


def newton(data):
    v = data["state"][4:]
    cols = [data["dx"][4:], data["dy"][4:], [a / 2 for a in acceleration(data["state"])]]

    def dot(u, v):
        return sum(x * y for x, y in zip(u, v))

    # The four velocity rows contain one angular-momentum constraint.
    system = [[dot(a, b) for b in cols] + [-dot(a, v)] for a in cols]
    for i in range(3):
        p = max(range(i, 3), key=lambda j: abs(system[j][i]))
        system[i], system[p] = system[p], system[i]
        ai = system[i][i]
        require(ai != 0, "singular correction")
        system[i] = [u / ai for u in system[i]]
        for k in range(3):
            if i != k:
                y = system[k][i]
                system[k] = [u - y * w for u, w in zip(system[k], system[i])]
    return tuple(row[-1] for row in system)


def residual(step):
    return sq(step["state"][4:]).sqrt()


def corrected(z, delta, factor):
    return tuple(v + factor * d for v, d in zip(z, delta))


def stage(z, profile, iterations, tol, history, centre=None, radius=None, step=None):
    for _ in range(iterations + 1):
        r = trial(*z, profile=profile, step=step)
        err = residual(r)
        history.append(
            dict(
                profile=profile,
                x=z[0],
                y=z[1],
                T=z[2],
                residual=err,
                steps=r["steps"],
                sampled_distance=r["sampled_distance"],
            )
        )
        if err < D(tol):
            return z
        if _ == iterations:
            break
        delta = newton(r)
        accepted = False
        for i in range(9):
            h = D(1) / (1 << i)
            candidate = corrected(z, delta, h)
            if (
                centre
                and radius
                and max(abs(candidate[j] - centre[j]) for j in (0, 1)) > radius
            ):
                continue
            # Accept a full step close to convergence without an extra flight.
            if err < D("1e-9") and max(map(abs, delta)) < D("1e-6"):
                accepted = True
                break
            try:
                comparison = trial(*candidate, profile=profile, gradient=False, step=step)
            except ValueError:
                continue
            if residual(comparison) < err:
                accepted = True
                break
        require(accepted, "no descent in the launch window")
        history[-1]["damping"] = h
        z = candidate
    raise ValueError(profile + " iteration budget exhausted")


def inspect(z, q, profile="wide", step=None):
    with localcontext() as ctx:
        ctx.prec = 100
        v = tuple(map(number, z))
        r = trial(*v, profile=profile, gradient=False, events=True, step=step)
        syz = []
        for e in r["events"]:
            if e["kind"].startswith("a"):
                x, y, a, b = e["state"][:4]
                s = x * a + y * b
                digit = 3 if s < 0 else (1 if x * x + y * y < s else 2)
                syz.append(str(digit))
        return dict(
            q_target=q,
            invariant_period=v[2] * binding(*v[:2]) ** D("1.5"),
            residual=residual(r),
            word="".join(syz),
            **r,
        )


def shoot(
    x, y, T, q, *, initial="float", final="wide", radius=None, history=None, iterations=15
):
    """Return a numerical launch and diagnostics, leaving proof to a verifier."""
    with localcontext() as ctx:
        ctx.prec = 100
        require(q >= 2 and q % 2 == 0, "q must be even")
        order = list(PROFILES)
        begin, end = order.index(initial), order.index(final)
        require(begin <= end, "bad precision range")
        trace = [] if history is None else history
        z = centre = tuple(map(number, (x, y, T)))
        for k in order[begin : end + 1]:
            tol = {"float": "1e-8", "middle": "1e-15", "wide": "1e-42", "deep": "1e-53"}[k]
            z = stage(
                z,
                k,
                iterations,
                tol,
                trace,
                centre,
                number(radius) if radius is not None else None,
            )
        root = dict(x=str(z[0]), y=str(z[1]), T=str(z[2]), masses=list(MASSES), G=1)
        diagnostics = inspect(z, q, final)
        return root, dict(
            status="numerical_only", history=trace, flight=diagnostics, credit=CREDIT
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("x", "y", "T"):
        parser.add_argument(name)
    parser.add_argument("q", type=int)
    parser.add_argument("--radius")
    parser.add_argument("--initial", choices=PROFILES, default="float")
    parser.add_argument("--final", choices=PROFILES, default="wide")
    parser.add_argument("--iterations", type=int, default=15)
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir()
    history = []
    try:
        root, diag = shoot(
            args.x,
            args.y,
            args.T,
            args.q,
            initial=args.initial,
            final=args.final,
            radius=args.radius,
            history=history,
            iterations=args.iterations,
        )
    except ValueError as exc:
        (args.output / "failure.json").write_text(
            json.dumps(
                dict(status="unresolved", reason=str(exc), history=history, credit=CREDIT),
                default=str,
                indent=2,
            )
            + "\n"
        )
        raise SystemExit(str(exc))
    (args.output / "launch.json").write_text(json.dumps(root, indent=2) + "\n")
    (args.output / "flight.json").write_text(json.dumps(diag, indent=2, default=str) + "\n")
    print("Numerical correction only", diag["flight"]["residual"])


if __name__ == "__main__":
    main()
