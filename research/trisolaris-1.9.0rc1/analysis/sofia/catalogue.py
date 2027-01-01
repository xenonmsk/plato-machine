"""Audit the published Sofia stability tables without integrating a trajectory."""

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
TOTAL = 971
REGIONS = {"Eight": 346, "Broucke": 101, "Intermediate_Moth": 147, "Shubart_S": 377}
CREDIT = (
    "Plato machine (by Konstantin Maltsev). AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2."
)


def require(ok, why):
    if not ok:
        raise ValueError(why)


def tables(folder):
    data = {}
    for line in (HERE / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split()
        require(Path(name).name == name and name.endswith(".txt"), "invalid manifest")
        raw = (folder / name).read_bytes()
        require(hashlib.sha256(raw).hexdigest() == digest, "source digest mismatch: " + name)
        data[name] = raw.decode("ascii").splitlines()
    require(len(data) == 8, "incomplete source set")
    return data


def numbered(lines, size):
    require(len(lines) == size, "incorrect row count")
    for i, line in enumerate(lines, 1):
        ident, *fields = line.split()
        require(ident == str(i) + ")", "incorrect row number")
        yield fields


def sources(data):
    rows = [x.split() for x in data["ics_971_100.txt"]]
    require(
        rows == list(numbered(data["ics_971_100_num.txt"], TOTAL)), "different numbered table"
    )
    index = {tuple(v): i for i, v in enumerate(rows, 1)}
    require(len(index) == TOTAL, "duplicate input")
    regions = {}
    for name, size in REGIONS.items():
        for values in numbered(data[name + "_num.txt"], size):
            j = index[tuple(values)]
            require(j not in regions, "overlapping region tables")
            regions[j] = name
    require(len(regions) == TOTAL, "missing region")
    return rows, regions


def arbq(x):
    return arb(x.numerator) / x.denominator


def spectrum(lines, j):
    require(
        len(lines) == 10
        and lines[:2] == [f"i.c. {j}", "eigenvalues:"]
        and lines[6] == "stability angles:"
        and not lines[9].strip(),
        "invalid spectrum record",
    )
    modes = []
    for k in (2, 4):
        real, sign, imag = lines[k].split()
        require(
            sign == "+" and imag.endswith("i") and lines[k + 1].split() == [real, "-", imag],
            "missing conjugate partner",
        )
        x, y, f = Q(real), Q(imag[:-1]), Q(lines[7 + (k - 2) // 2])
        require(-1 < x < 1 and y > 0 and 0 < f < Q(1, 2), "invalid unit-circle data")
        require(abs(x * x + y * y - 1) <= Q(2, 10**40), "unit-circle discrepancy")
        angle = arb.pi() * 2 * arbq(f)
        require(
            abs(angle.cos() - arbq(x)) < arb(4) / 10**40
            and abs(angle.sin() - arbq(y)) < arb(4) / 10**40,
            "inconsistent frequency",
        )
        modes.append((x, y, f))
    return tuple(modes)


def gap(u, v, order):
    """Minimum distance in turns, allowing both signs and pure multiples."""
    den = u.denominator * v.denominator
    a = u.numerator * v.denominator
    b = v.numerator * u.denominator
    best = min(
        (abs((k * a + j * b + den // 2) % den - den // 2), k, j)
        for k in range(order + 1)
        for j in range(k - order, order - k + 1)
        if k or j > 0
    )
    return Q(best[0], den), *best[1:]


def rotation(w, v):
    return len(w) == len(v) and (v in w + w or v[::-1] in w + w)


def audit(data):
    rows, regions = sources(data)
    words = list(numbered(data["syzygies971.txt"], TOTAL))
    e = data["res_eig_angles.txt"]
    require(len(e) == TOTAL * 10, "wrong spectral table length")
    periods = defaultdict(list)
    results = []
    modes = {}
    previous = 0
    with ctx.workprec(400):
        for i, record in enumerate(rows, 1):
            x, y, t, p = map(Q, record)
            b = Q(5, 2) - 3 * (x * x + y * y)
            require(
                min(x, y, b, t, p) > 0 and previous <= p,
                "unexpected physical values or ordering",
            )
            require(
                abs(t * t * b**3 - p * p) < 2 * p * p / 10**99, "inconsistent invariant period"
            )
            previous = p
            periods[p].append(i)
            s = spectrum(e[10 * i - 10 : 10 * i], i)
            modes[i] = tuple(sorted(s))
            w, n = words[i - 1]
            require(
                set(w) <= {"1", "2", "3"}
                and w.startswith("2")
                and len(w) == int(n)
                and all(a != b for a, b in zip(w, w[1:] + w[0], strict=True)),
                "malformed word",
            )
            u, v = sorted((s[0][2], s[1][2]), reverse=True)
            d, k, j = gap(u, v, 4)
            h, m, r = gap(u, v, 24)
            results.append(
                dict(
                    row=i,
                    region=regions[i],
                    period_group=periods[p][0],
                    events=len(w),
                    real_rounds_to_one=any(float(z[0]) == 1 for z in s),
                    close_to_real_boundary=any(z[0] >= 1 - Q(1, 10**40) for z in s),
                    gap4=str(d),
                    k4=k,
                    l4=j,
                    gap24=str(h),
                    k24=m,
                    l24=r,
                )
            )
    counts = Counter(map(len, periods.values()))
    require(set(counts) <= {1, 2}, "unexpected period multiplicity")
    literal = 0
    swapped = 0
    for group in periods.values():
        if len(group) == 1:
            continue
        i, j = group
        a, b = words[i - 1][0], words[j - 1][0]
        require(rotation(a, b), "different words in an equal-period group")
        require(modes[i] == modes[j], "different spectra in an equal-period group")
        require(regions[i] == regions[j], "different regions in an equal-period group")
        swapped += e[10 * i - 8] != e[10 * j - 8]
        literal += a == b
    summary = dict(
        starts=len(rows),
        period_groups=len(periods),
        singleton_groups=counts[1],
        pairs=counts[2],
        identical_words=literal,
        mode_swaps=swapped,
        binary64_real_one=sum(v["real_rounds_to_one"] for v in results),
        binary64_real_one_groups=len(
            {v["period_group"] for v in results if v["real_rounds_to_one"]}
        ),
        boundary_rows=[v["row"] for v in results if v["close_to_real_boundary"]],
        credit=CREDIT,
    )
    for order in [4, 24]:
        label = "gap" + str(order)
        smallest = min(results, key=lambda v: Q(v[label]))
        summary["nearest_" + str(order)] = {
            k: smallest[k] for k in ("row", label, "k" + str(order), "l" + str(order))
        }
    return summary, results


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    p.add_argument("folder", type=Path)
    p.add_argument("-o", "--output", type=Path, required=True)
    args = p.parse_args()
    summary, rows = audit(tables(args.folder))
    args.output.mkdir()
    with (args.output / "screen.csv").open("x", newline="") as f:
        csvout = csv.DictWriter(f, fieldnames=list(rows[0]))
        csvout.writeheader()
        csvout.writerows(rows)
    text = json.dumps(summary, indent=2, allow_nan=False)
    (args.output / "summary.json").write_text(text + "\n")
    print(text)
    print("Published table consistency only. No integration or KAM test.")


if __name__ == "__main__":
    main()
