"""Match independently refined parameters to printed reference files."""

import argparse
import hashlib
import itertools
import json
from decimal import Decimal as D
from decimal import localcontext
from pathlib import Path

from precision import jobs
from score import check, load, records


def canonical(w):
    check(w and set(w) <= set("123"), "Invalid crossing labels")
    return min(
        (s + s)[i : i + len(s)]
        for p in itertools.permutations("123")
        for v in (w, w[::-1])
        for s in (v.translate(str.maketrans("123", "".join(p))),)
        for i in range(len(s))
    )


def relative(z, w):
    real, imag = z
    x, y = w
    return (((real - x) ** 2 + (imag - y) ** 2) / (x * x + y * y)).sqrt()


def numeric(line):
    row = line.split()
    if len(row) == 1:
        return D(row[0]), D(0)
    a, sign, b = row
    check(sign in ("+", "-") and b.endswith("i"), "Unknown complex format")
    return D(a), D(sign + b[:-1])


def check_row(row, ref, table):
    n = ref - 1
    check(0 <= n < len(table["euler"]), "Reference row outside table")
    d = row["parameters"]
    keys = ("vx", "vy", "T", "T_star", "x", "y", "T_free")
    wanted = table["euler"][n].split() + table["free"][n].split()[:3]
    errors = {k: abs(D(d[k]) / D(s) - 1) for k, s in zip(keys, wanted, strict=True)}
    check(table["eigen"][11 * n].split()[1] == str(ref), "Eigenvalue row number")
    expected = [numeric(table["eigen"][11 * n + j]) for j in range(1, 5)]
    actual = [tuple(map(D, q)) for q in row["stability"]["multipliers"]]
    spectral = min(
        max(relative(a, b) for a, b in zip(actual, c, strict=True))
        for c in itertools.permutations(expected)
    )
    exponent = abs(
        D(row["stability"]["log_spectral_radius"]) / D(table["growth"][n].split()[-1]) - 1
    )
    sequence = canonical(row["sampled_syzygy"]) == canonical(table["words"][n].split()[0])
    return dict(
        reference=ref,
        parameters_equal_as_printed=not any(errors.values()),
        maximum_relative_gap=str(max(errors.values())),
        multipliers_relative_gap=str(spectral),
        exponent_relative_gap=str(exponent),
        same_word_up_to_symmetries=sequence,
        classification=row["stability"]["classification"],
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("audit", type=Path)
    ap.add_argument("precision", type=Path)
    for key in ("euler", "free", "eigen", "growth", "words"):
        ap.add_argument("--" + key, type=Path, required=True)
    args = ap.parse_args()
    tables = {}
    hashes = {}
    for k in ("euler", "free", "eigen", "growth", "words"):
        raw = getattr(args, k).read_bytes()
        hashes[k] = hashlib.sha256(raw).hexdigest()
        tables[k] = raw.decode().splitlines()
        check(len(tables[k]) == 4860 * (11 if k == "eigen" else 1), "Reference file dimensions")
    comparisons = []
    with localcontext() as ctx:
        ctx.prec = 160
        for path, i, tag in jobs(args.audit):
            arm = tag.split("-")[0]
            controls = list(records(args.audit / (arm + "-audit.jsonl")))
            ref = [r for r in controls if r["confirmed"]][i - 1]["reference"]
            obj = load(args.precision / (tag + ".json"))
            digest = hashlib.sha256(path.read_bytes().splitlines()[i - 1].strip()).hexdigest()
            check(digest == obj["input_sha256"], "Changed refinement input")
            if ref["matched"]:
                comparisons.append(dict(source=tag, **check_row(obj, ref["closest"], tables)))
            else:
                comparisons.append(dict(source=tag, reference=None))
    print(json.dumps(dict(source_sha256=hashes, rows=comparisons), indent=2))


if __name__ == "__main__":
    main()
