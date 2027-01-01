"""Certify Fourier norms of the actual normalized half-turns."""

import argparse
import csv
import hashlib
import io
import json
import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "asymmetric"))
from orbit import PI, Box, cube, inspect, pair, profiles, require, witness  # noqa: E402

K = 6
SCALE = 2**175
EXTRA = [(5, 1, 10, 163, n, 80, 70) for n in (1, -1)]

PROBES = (
    (129, 52, 57, 16399, 53),
    (121, 5, 294, 4096, 53),
    (43, 7, 25, 801, 11),
    (32, 2, 51, 5861, 89),
    (130, 23, 17, 1004, 17),
    (2688, 389, 969, 400, 7),
    (61, 11, 8, 301, 5),
    (56, 18, 37, 17860, 89),
)


def source(probes=False):
    extra = [(*v, n, 80, 70) for *v, k in PROBES for n in (k, -k)]
    groups = (
        (("../analysis/hypotheses", extra),)
        if probes
        else (("asymmetric", profiles()), ("period_law", EXTRA))
    )
    for group, specs in groups:
        rows = json.loads((HERE.parent / group / "receipts.json").read_bytes())
        for key, row in zip(specs, rows, strict=True):
            require(row == witness("half", key, row["raw"]), "source identity")
            orbit = inspect(row["raw"], key)
            raw = "".join(
                f"{math.floor(x.lo * SCALE)} {math.ceil(x.hi * SCALE)}\n"
                for x in orbit["launch"]
            )
            yield key, row["sha256"], raw, orbit


def record(key, digest, launch, raw):
    return dict(
        inputs=list(key),
        source=digest,
        launch=launch,
        record=raw,
        sha256=hashlib.sha256(raw.encode()).hexdigest(),
    )


def integrate(key, digest, launch):
    raw = subprocess.run(
        [HERE / "build/spectrum", *map(str, key[:5])],
        input=launch,
        check=True,
        text=True,
        capture_output=True,
    ).stdout
    return record(key, digest, launch, raw)


def parse(key, raw, label="anchor"):
    start, *mid, end = raw.splitlines()
    require(
        start.split() == [label, "1", *map(str, key[:5]), "96", "24", str(K), "224"]
        and end == "complete",
        "profile",
    )
    a = {}
    fields = {axis + str(j) for axis in "xy" for j in (*range(-K, K + 1), "d")}
    for row in mid:
        label, *vals = row.split()
        require(label in fields and len(vals) == 4, "field")
        fields.remove(label)
        m, e, r, f = map(lambda t: int(t, 16), vals)
        require(r >= 0 and abs(e) < 4096 and abs(f) < 4096, "dyadic")
        c = m * Q(2) ** e
        rad = r * Q(2) ** f
        a[label] = Box(c - rad, c + rad)
    require(not fields, "missing data")
    return a


def root(x):
    return Box(cube(x.lo).lo, cube(x.hi).hi)


def modes(a, axis, endpoints):
    coeff = {j: a[f"{axis}{j}"] for j in range(-K, K + 1)}
    total = a[axis + "d"]
    rem = total - sum(c.square() * j**2 for j, c in coeff.items())
    require(rem.hi >= 0, "Parseval")
    tail = Box(Q(2, K) * rem.hi).sqrt().hi
    for sign, z in zip((1, -1)[: len(endpoints)], endpoints, strict=True):
        low = sum(v * (sign if k % 2 else 1) for k, v in coeff.items())
        require((low + Box(-tail, tail)).overlaps(z), "inconsistent Fourier endpoint")
    coeff[0] = coeff[0] - 1
    return coeff, tail


def projection(coeff, a, b, c, p, n):
    # Coefficient of the eccentricity eigenfunction, normalized by the
    # signed leading scale. All masses here have a>b and n is nonzero.
    beta = c / (a + b + c)
    r = Box(n) / p
    ep = root((1 - beta) * r.square())
    e = (3 * coeff["x-1"] - coeff["x1"]) / 5
    test_ratio = e / (beta * Q(a - b, a + b) * ep * r)
    require(
        Q(88, 100) < test_ratio.lo <= test_ratio.hi < Q(101, 100), "eccentricity projection"
    )
    return dict(zip(("projection_low", "projection_high"), pair(test_ratio, 16), strict=True))


def bounds(key, t, a):
    first, second, third, p, n = key[:5]
    u = Q(abs(n), p)
    ep = cube(Q(first + second, first + second + third) * u**2)

    def endpoint(data):
        _, _, e, h = data
        length = root((PI * p / ((p - n) * h)).square())
        return length, length * ep / e

    xs, ys = zip(endpoint(t["launch"]), endpoint(t["swap"]), strict=True)
    return limits(a, xs, ys, u, ep)


def limits(a, xs, ys, u, ep):
    x, X = modes(a, "x", xs)
    y, Y = modes(a, "y", ys)
    odd = sum(z.abs_upper() for j, z in x.items() if j % 2) + X
    even = sum(z.abs_upper() for j, z in x.items() if j % 2 == 0) + X
    mean = y[0].abs_upper()
    spread = sum(z.abs_upper() for j, z in y.items() if j) + Y
    ell = (3 * x[-1] - x[1]) / 5
    dev = x.copy()
    dev[-1] = x[-1] - 3 * ell / 2
    dev[1] = x[1] + ell / 2
    off = sum(z.abs_upper() for j, z in dev.items() if j % 2) + X
    return dict(
        x_odd=odd / u,
        x_even=even / u**2,
        y_mean=mean / ep.square().lo,
        y_osc=spread / ep.square().lo,
        x_tail=X,
        y_tail=Y,
        x_ratio=(odd + even - X) / u,
        off_odd=off / u**2,
        ell_scaled=ell.abs_upper() / (u * ep.lo),
    )


def review(rows, fresh=False, probes=False):
    out = []
    for (key, checksum, launch, t), stored in zip(source(probes), rows, strict=True):
        require(stored == record(key, checksum, launch, stored["record"]), "different inputs")
        a = parse(key, stored["record"])
        if fresh:
            b = parse(key, integrate(key, checksum, launch)["record"])
            require(all(a[k].overlaps(b[k]) for k in a), "different enclosures")
            a = b
        data = bounds(key, t, a)
        check_limits(data)
        out.append(
            dict(
                a=key[0],
                b=key[1],
                c=key[2],
                p=key[3],
                n=key[4],
                **projection(a, key[0], key[1], Box(key[2]), Box(key[3]), key[4]),
                **{k: pair(Box(q), 24)[1] for k, q in data.items()},
            )
        )
    return out


def format_csv(rows):
    stream = io.StringIO()
    w = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return stream.getvalue()


CAPS = dict(x_odd=Q(15, 100), x_even=Q(3, 2), y_mean=Q(45, 100), y_osc=Q(5, 100))


def check_limits(data):
    for key, threshold in CAPS.items():
        require(data[key] < threshold, key + " exceeds the admissible cap")


def table(probes=False, fresh=False):
    stem = "probe" if probes else "receipts"
    rows = json.loads((HERE / f"{stem}.json").read_bytes())
    original = review(rows, False, probes)
    require(format_csv(original) == (HERE / f"{stem}.csv").read_text(), "summary mismatch")
    return review(rows, True, probes) if fresh else original


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--integrate", action="store_true")
    cli.add_argument("--probes", action="store_true", help="only the extra 16 fixed tests")
    args = cli.parse_args()
    data = table(args.probes, args.integrate)
    print(len(data), "normalized solutions fit the four strict bounds.")
    print(
        "Fresh Fourier enclosures." if args.integrate else "Stored Fourier enclosures assumed."
    )
    print("Half-turn root and geometry enclosures are inputs in either mode.")
    for k in CAPS:
        print(k, max(row[k] for row in data))
