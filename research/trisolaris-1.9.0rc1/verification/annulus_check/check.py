"""Check labelled periodic orbits with a separate unscaled edge integrator."""

import argparse
import csv
import hashlib
import json
import math
import subprocess
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "annuli/sample"
S = 2**202
R = Q(1, 2**113)


def need(ok, label):
    if not ok:
        raise ValueError(label)


class B:
    def __init__(self, left, right=None):
        self.l = Q(left)
        self.r = Q(left if right is None else right)
        need(self.l <= self.r, "reversed endpoints")

    def __add__(self, y):
        return B(self.l + y.l, self.r + y.r) if isinstance(y, B) else B(self.l + y, self.r + y)

    __radd__ = __add__

    def __neg__(self):
        return B(-self.r, -self.l)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        if not isinstance(y, B):
            y = B(y)
        xs = [a * b for a in (self.l, self.r) for b in (y.l, y.r)]
        return B(min(xs), max(xs))

    __rmul__ = __mul__

    def __truediv__(self, y):
        if not isinstance(y, B):
            y = B(y)
        need(y.l > 0, "nonpositive denominator")
        return self * B(1 / y.r, 1 / y.l)

    def sqrt(self):
        need(self.l > 0, "nonpositive radicand")
        return B(
            Q(math.isqrt(math.floor(self.l * S * S)), S),
            Q(1 + math.isqrt(math.floor(self.r * S * S)), S),
        )

    def size(self):
        return max(abs(self.l), abs(self.r))

    def floor_grid(self, scale):
        return B(Q(math.floor(self.l * scale), scale), Q(math.ceil(self.r * scale), scale))

    def hex_bounds(self):
        return f"{math.floor(self.l * S):x} {math.ceil(self.r * S):x}"

    def bounds(self, scale):
        return [math.floor(self.l * scale), math.ceil(self.r * scale)]


def pi():
    def atan(q):
        a = sum(Q((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(52))
        return B(a, a + Q(1, 105 * q**105))

    return 16 * atan(5) - 4 * atan(239)


def tangent(p, n):
    a = (pi() * n / (2 * (p - n))).floor_grid(2**244)
    need(a.size() < Q(1, 4), "large angle")

    def series(start):
        t = B(1)
        for i in range(25, 0, -1):
            t = (1 - a * a * t / ((2 * i + start) * (2 * i + start - 1))).floor_grid(2**244)
        err = Q(1, 4**52 * math.factorial(52))
        return t + B(-err, err)

    return a * series(1) / series(0)


def prepare(row):
    p, n, steps, bits = row["inputs"]
    need(
        type(p) is int
        and type(n) is int
        and 8 * abs(n) <= p <= 10**5
        and n
        and math.gcd(p, n) == 1,
        "winding input",
    )
    need((steps, bits) == (80, 112), "incorrect primary box")
    raw = row["raw"]
    need(row["sha256"] == hashlib.sha256(raw.encode()).hexdigest(), "receipt digest")
    header, *lines, end = raw.splitlines()
    need(header == f"quarter 1 {p} {n} 80 112 224 22" and end == "success", "primary header")
    center = []
    for j in range(4):
        [line] = [line for line in lines if line.startswith(f"z{j} ")]
        a, b, c, d = map(lambda s: int(s, 16), line.split()[1:])
        need(c == 0 and d == 0 and abs(b) < 1024, "center not exact")
        center.append(Q(a) * Q(2) ** b)
    tan = tangent(p, n)
    data = [str(1 if n > 0 else -1), tan.hex_bounds()] + [B(z).hex_bounds() for z in center]
    return "\n".join(data) + "\n", center, tan


def inverse(a):
    b = [
        [((x.l + x.r) / 2) for x in row] + [Q(i == j) for j in range(4)]
        for i, row in enumerate(a)
    ]
    for i in range(4):
        k = max(range(i, 4), key=lambda j: abs(b[j][i]))
        b[i], b[k] = b[k], b[i]
        pivot = b[i][i]
        need(pivot, "singular")
        b[i] = [x / pivot for x in b[i]]
        for j in range(4):
            if j == i:
                continue
            b[j] = [x - b[j][i] * y for x, y in zip(b[j], b[i], strict=True)]
    return [row[4:] for row in b]


def norm(a):
    return max(sum(x.size() for x in row) for row in a)


def verify(row, raw):
    _, center, tan = prepare(row)
    p, n = row["inputs"][:2]
    header, *lines, footer = raw.splitlines()
    need(
        header == "edge 1 202 64 32 18 113" and len(lines) == 28 and footer == "ok",
        "incomplete flight",
    )

    def dyad(s):
        need(1 <= len(s) <= 64, "dyadic length")
        x = int(s, 16)
        need(-(2**252) < x < 2**252, "dyadic range")
        return Q(x, S)

    def read(line):
        lo, hi = line.split()
        return B(dyad(lo), dyad(hi))

    a = list(map(read, lines))
    residual = a[:4]
    J = [a[i : i + 4] for i in range(4, 20, 4)]
    C = inverse(J)
    D = [
        [sum(C[i][k] * J[k][j] for k in range(4)) - int(i == j) for j in range(4)]
        for i in range(4)
    ]
    defect = max(sum(C[i][k] * residual[k] for k in range(4)).size() for i in range(4))
    ratio = norm(D) + defect / R
    need(ratio < 1, f"inclusion failed {float(norm(D))}, {float(defect / R)}")
    x, y, z, t = a[20:24]
    need((y - x * tan).l > 0 and ((z - x / 2) + (t - y / 2) * tan).l > 0, "orientation")
    need(all(v.l > 0 for v in a[24:]), "geometric/derivative guard lost")
    v, w, e, h = [B(c - R, c + R) for c in center]
    need((w * n).l > 0 and e.l > 0 and e.r < 1 and h.l > 0 and v.l > 0, "launch")
    U0 = 1 + e / (1 + e / 2) + e / (1 - e / 2)
    U1 = (
        B(1) / (x * x + y * y).sqrt()
        + B(1) / (z * z + t * t).sqrt()
        + B(1) / ((z - x) * (z - x) + (t - y) * (t - y)).sqrt()
    )
    energy = U0 - (v * v) / 2 - 2 * w * w / (3 * e * e)
    need(U0.l > U1.r > 0 and energy.l > 0, "ordered extrema and positive binding required")
    low = 2 * energy / U0 - 1
    high = 2 * energy / U1 - 1
    need(low.r < 0 < high.l, "virial range")
    k = B(max(-low.r, high.l), max(-low.l, high.r))
    T = (2 * energy).sqrt() * 2 * energy * (p - n) * h
    return dict(
        period=T,
        thickness=k,
        oscillation=(U0 - U1) / energy,
        ratio=k * (p * p) / (n * n),
        quality=ratio,
        guards=a[24:],
    )


PINS = ["receipts.json", "orbits.csv", "splitting.json"]
SHA = [
    "4318dd542c130dd09dfc8d76e96a958e83ad303b616c98ca8d7f16296af34f6c",
    "d3ceb786b18bdab5d347f777318dc89c4317b8770ad651ea7c45f1e4301a2e1d",
    "168576b5f647b610ba3b4556c7f31c43015ccba91b118e06bcc270ab2a600951",
]
SAMPLE = HERE / "edge.json"


def digest(b):
    return hashlib.sha256(b).hexdigest()


def check(rows, table, tests, records):
    need(len(records) == len(rows) == len(table) == 30 and len(tests) == 15, "grid size")
    grid = {}
    for row, line, record in zip(rows, table, records, strict=True):
        p, n = row["inputs"][:2]
        need(
            (p, n) not in grid and (int(line["p"]), int(line["n"])) == (p, n),
            "duplicate or missing winding",
        )
        need(
            record["inputs"] == [p, n] and record["quarter"] == row["sha256"], "cross-reference"
        )
        need(record["worker_input"] == prepare(row)[0], "changed worker input")
        need(record["edge_sha256"] == digest(record["raw"].encode()), "edge digest")
        d = verify(row, record["raw"])
        for k in ("period", "thickness", "oscillation", "ratio"):
            need(
                max(Q(line[k + "_lo"]), d[k].l) <= min(Q(line[k + "_hi"]), d[k].r),
                f"{k} disagrees",
            )
        grid[p, n] = d
    passed = 0
    seen = set()
    for trial in tests:
        p, n = trial["p"], trial["n"]
        need(n > 0 and (p, n) not in seen, "comparison index")
        seen.add((p, n))
        plus, minus = grid[p, n], grid[p, -n]
        r = Q(n, p)
        a = (plus["thickness"] - minus["thickness"]) / (r**3)
        b = (minus["period"] - plus["period"]) / (pi() * p * r**5)
        need(a.l > 0 and b.l > 0, "ordering lost")
        for key, v in (("scaled_thickness", a), ("scaled_period", b)):
            lo, hi = map(Q, trial[key])
            need(max(lo, v.l) <= min(hi, v.r), "split mismatch")
        if trial["prespecified"]:
            need(
                2 < a.l <= a.r < Q(11, 5) and Q(33, 100) < b.l <= b.r < Q(35, 100),
                "held-out comparison",
            )
            passed += 1
    need(passed == 8, "held-out count")
    return grid


def generate(row):
    data = prepare(row)[0]
    t = subprocess.run(
        [HERE / "build/edges"], capture_output=True, text=True, input=data, check=True
    )
    need(not t.stderr, "worker diagnostic")
    return dict(
        inputs=row["inputs"][:2],
        quarter=row["sha256"],
        worker_input=data,
        raw=t.stdout,
        edge_sha256=digest(t.stdout.encode()),
    )


def inputs():
    need([digest((SOURCE / k).read_bytes()) for k in PINS] == SHA, "paired inputs changed")
    rows = [r for r in json.loads((SOURCE / PINS[0]).read_text()) if r["group"] == "series"]
    with (SOURCE / PINS[1]).open() as f:
        table = list(csv.DictReader(f))
    tests = json.loads((SOURCE / PINS[2]).read_text())
    return rows, table, tests


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--integrate", action="store_true")
    cli.add_argument("-o", type=Path, help="write a fresh record to an unused path")
    args = cli.parse_args()
    rows, table, tests = inputs()
    if args.integrate:
        records = [generate(r) for r in rows]
    else:
        need(not args.o, "use --integrate to write")
        records = json.loads(SAMPLE.read_text())
    grid = check(rows, table, tests, records)
    if args.o:
        with args.o.open("x") as f:
            print(json.dumps(records, indent=2), file=f)
    elif args.integrate:
        need(records == json.loads(SAMPLE.read_text()), "edge replay differs")
    print(
        "Fresh edge integration."
        if args.integrate
        else "Stored flow and derivative enclosures assumed."
    )
    print("30 strict inclusions, 15 ordered pairs, 8 prespecified tests.")
    print(
        "Maximum weighted inclusion ratio below",
        math.ceil(max(d["quality"] for d in grid.values()) * 10**16),
        "/ 10^16",
    )
    print(
        "Maximum period width below",
        math.ceil(max(d["period"].r - d["period"].l for d in grid.values()) * 10**36),
        "/ 10^36",
    )


if __name__ == "__main__":
    main()
