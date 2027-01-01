"""Run or verify the comparison defined in protocol.md."""

import argparse
import json
import os
import resource
import sys
import time
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from solve import CASES, S, need, region, solve, sources, trajectory  # noqa: E402

# isort: split
import bridge  # noqa: E402
import discover  # noqa: E402

PROTOCOL = "5fc4ecb4f233f6c7a1f7f36ca553e69be5d73300b8e324b3863e93b86ad8b4a5"
ARMS = ("midpoint", "theory")
TARGETS = ((3, 1, 652, 3), (2, 1, 2935, 3), (3, 2, 8152, 3))
MODES = ("rough", "slope", "refine", "point", "box")


def check_sources():
    need(
        sha256((HERE / "protocol.md").read_bytes()).hexdigest() == PROTOCOL, "protocol mismatch"
    )
    for line in (HERE / "sources.sha256").read_text().splitlines():
        expected, name = line.split()
        need(
            sha256((HERE / name).read_bytes()).hexdigest() == expected,
            "source mismatch " + name,
        )


def seed(args, arm):
    a, b, q, n = region(args)
    case = next(row for row in CASES if row[:2] == (a, b))
    if arm == "midpoint":
        return Q(round(S * ((Q(case[3]) + Q(case[4])) / 2)), S)
    need(arm == "theory", "arm")
    with localcontext() as ctx:
        ctx.prec = 65
        M = Decimal(a + b)
        d = Decimal(a - b) / M
        t = (Decimal(n) / args[2]) ** (Decimal(1) / 3)

        def gap(c):
            beta = c / (M + c)
            f = (M / (M + c)) ** (Decimal(1) / 3)
            Z = (f * d / t) ** 2
            C4 = (171 / beta - 132) / 256 - 675 * Z / 2048
            C6 = (
                Decimal(2507) / 72
                - 325 * beta / 48
                + Z
                * (
                    -171 / (256 * beta)
                    + Decimal(34917) / 4096
                    + 3615 * beta / 1024
                    - 18225 * beta * beta / 1024
                )
                - 2475 * Z * Z / 2048
            )
            return Decimal(97) / 16 - 225 * Z / 256 + t**4 * f * f * C4 + t**6 * C6

        low, high = map(Decimal, case[3:5])
        need(gap(low) < 0 < gap(high), "unbracketed contrast")
        for _ in range(125):
            mid = (low + high) / 2
            if gap(mid) < 0:
                low = mid
            else:
                high = mid
        c = Q((low + high) / 2)
    return Q(round(c * S), S)


def stamp():
    def cpu(who):
        r = resource.getrusage(who)
        return round((r.ru_utime + r.ru_stime) * 10**6)

    return cpu(resource.RUSAGE_SELF), cpu(resource.RUSAGE_CHILDREN), time.monotonic_ns()


def cost(s):
    a, b, t = [x - y for x, y in zip(stamp(), s, strict=True)]
    return dict(self_cpu_us=a, children_cpu_us=b, cpu_us=a + b, wall_ns=t)


def trial(src, args, arm):
    calls = {k: 0 for k in MODES}
    solve_native = bridge.solve

    def measured(query):
        calls[query.split()[0]] += 1
        return solve_native(query)

    record = dict(inputs=list(args), arm=arm, calls=calls, changes=[], status="unresolved")
    with patch.object(discover, "solve", measured), patch.object(bridge, "solve", measured):
        start = stamp()
        try:
            a, b, q, _ = region(args)
            c = seed(args, arm)
            record["seed"] = str(c)
            record["seed_time"] = cost(start)
            first = stamp()
            for _ in range(7):
                direct, Tp, Dp = trajectory(a, b, q, 1, c)
                retro, Tm, Dm = trajectory(a, b, q, -1, c)
                need(Dm != Dp, "zero predictor derivative")
                step = round((Tm - Tp) * S / (Dm - Dp))
                record["changes"].append(step)
                if abs(step) * 10**31 < S:
                    break
                c -= Q(step, S)
            else:
                raise ValueError("mass correction failed")
            record["correction"] = cost(first)
            center = [int(x * S) for x in [c] + direct + retro]
            first = stamp()
            result = solve(src, args, center)
            need(Q(result["mass"][1]) - Q(result["mass"][0]) < Q(1, 10**30), "wide enclosure")
            record["certification"] = cost(first)
            record["result"] = result
            record["status"] = "confirmed"
        except (OSError, ValueError, ArithmeticError) as e:
            record["reason"] = str(e)
        record["total"] = cost(start)
    return record


def schedule():
    for i, t in enumerate(TARGETS):
        for arm in ARMS if i != 1 else ARMS[::-1]:
            yield t, arm


def run(out):
    check_sources()
    need(not out.exists(), "provide a new output file")
    start = stamp()
    src = sources()
    report = dict(
        protocol=PROTOCOL,
        setup=cost(start),
        priority=os.getpriority(os.PRIO_PROCESS, 0),
        samples=[],
    )
    for args, arm in schedule():
        t = trial(src, args, arm)
        report["samples"].append(t)
        print(*args, arm, t["status"], len(t["changes"]), t["calls"], t["total"], flush=True)
    with out.open("x") as f:
        print(json.dumps(report, indent=2), file=f)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    run(cli.parse_args().output)
