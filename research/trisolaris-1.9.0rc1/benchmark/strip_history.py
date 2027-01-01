"""Check previous timed journals for grid and result overlap with protocol 3."""

import argparse
import json
from decimal import Decimal
from hashlib import sha256
from pathlib import Path

from score import ARMS, check, records


def inside(x, y):
    return 150 < 256 * x < 156 and 54 < 256 * y < 171


def check_history(source):
    summary = {}
    for arm in ARMS:
        path = source / (arm + ".jsonl")
        cells = roots = 0
        for row in records(path):
            d = row["data"]
            if row["kind"] == "cell":
                cells += 1
                step = 3 / 2 ** d["level"]
                check(
                    not inside(d["i"] * step, d["j"] * step), "Previous site inside the strip"
                )
            if row["kind"] == "result" and d["status"] == "pass":
                roots += 1
                x, y = (Decimal(d["root"][k]) for k in ("vx", "vy"))
                check(not inside(x, y), "Previous accepted solution inside the strip")
        check(cells > 0, "Empty history")
        summary[arm] = dict(
            sha256=sha256(path.read_bytes()).hexdigest(),
            checked_sites=cells,
            checked_passes=roots,
            inside=0,
        )
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("logs", nargs="+", type=Path)
    print(json.dumps([check_history(path) for path in p.parse_args().logs], indent=2))
