"""Extend Fourier membership directly to the nine local crossing boxes."""

import argparse
import hashlib
import json
import math
import subprocess
import sys

from anchor import (
    HERE,
    PI,
    SCALE,
    Box,
    Q,
    check_limits,
    format_csv,
    limits,
    pair,
    parse,
    projection,
    record,
    require,
    root,
)

sys.path.insert(0, str(HERE.parent / "clock_crossing"))
from verify import ARCHIVE, REPORT, S, run  # noqa: E402


def enclose(m, k):
    c = Q(m, S)
    r = Q(1, 2**k)
    return Box(c - r, c + r)


def local_inputs():
    raw = ARCHIVE.read_bytes()
    archive = json.loads(raw)
    expected = json.loads(REPORT.read_bytes())
    digest = hashlib.sha256(raw).hexdigest()
    require(expected["sha256"] == digest, "crossing digest")
    require(run(archive) == expected["studies"], "crossing domains")
    for i, t in enumerate(archive):
        for k, row in enumerate(t["local"]):
            cp, cc, *values = row["center"]
            power, hc, hp = row["profile"]
            a, b = row["a"], row["b"]
            p, c = enclose(cp, hp), enclose(cc, hc)
            for j, n in enumerate((1, -1)):
                z = [enclose(v, power) for v in values[4 * j : 4 * j + 4]]
                launch = "".join(
                    f"{math.floor(x.lo * SCALE)} {math.ceil(x.hi * SCALE)}\n"
                    for x in (c, p, *z)
                )
                yield (a, b, i, k, n), digest, launch, (p, c, z)


def compute(key, digest, launch):
    raw = subprocess.run(
        [HERE / "build/spectrum", *map(str, key), "local"],
        input=launch,
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    return record(key, digest, launch, raw)


def bound(key, t, a):
    first, second, _, _, n = key
    p, c, z = t
    u = p.inverse()
    ep = root(Box(first + second) / (first + second + c) * u.square())
    length = root((PI * p / ((p - n) * z[3])).square())
    return limits(a, [length], [length * ep / z[2]], u.lo, ep)


def audit(rows, fresh=False):
    result = []
    for (key, digest, launch, t), stored in zip(local_inputs(), rows, strict=True):
        require(stored == record(key, digest, launch, stored["record"]), "different box")
        a = parse(key, stored["record"], "local")
        if fresh:
            b = parse(key, compute(key, digest, launch)["record"], "local")
            require(all(a[k].overlaps(b[k]) for k in a), "unmatched Fourier data")
            a = b
        data = bound(key, t, a)
        check_limits(data)
        result.append(
            dict(
                a=key[0],
                b=key[1],
                study=key[2],
                box=key[3],
                sense=key[4],
                **projection(a, key[0], key[1], t[1], t[0], key[4]),
                **{k: pair(Box(q), 24)[1] for k, q in data.items()},
            )
        )
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--integrate", action="store_true")
    args = cli.parse_args()
    rows = json.loads((HERE / "local.json").read_bytes())
    saved = audit(rows)
    require(format_csv(saved) == (HERE / "local.csv").read_text(), "changed table")
    if args.integrate:
        audit(rows, True)
    print(len(saved), "oriented local boxes satisfy all four strict bounds.")
    print(
        "Fresh Fourier enclosures." if args.integrate else "Stored Fourier enclosures assumed."
    )
    print("The crossing worker inputs are assumed in either mode.")
