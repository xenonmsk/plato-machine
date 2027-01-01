"""Which complete words occur inside a validated rest-to-rest shooting box?"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
import zipfile
from itertools import permutations
from pathlib import Path

from word_bounds import (
    CREDIT,
    HERE,
    Q,
    cells,
    compare,
    decimal,
    digits,
    domain,
    read,
    require,
    save,
)

sys.path.insert(0, str(HERE.parent / "arb_mass"))
import prove as mass  # noqa: E402

EXAMPLES = mass.HERE / "examples"
FORMAT = "trisolaris.periodic-word.v1"
SOURCE_SHA256 = "effd39908b692c327f18d1614d2d4878d957b09326af9b9dbeef37f0693688a9"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def plan(proof, count, profile=1, step="0.055"):
    """Choose an enclosing release cell and one extra crossing as a time guard."""
    require(type(count) is int and 1 <= count <= 63, "Expected 1 to 63 crossings before rest")
    xyz = proof["arithmetic"]["root_box"]
    start = {k: decimal(sum(cells.interval(xyz[k])) / 2) for k in ("x", "y")}
    parameters = proof["parameters"]
    return dict(
        **start,
        masses=proof["release"]["masses"],
        bits=min(parameters[3] - 1, 175),
        mass_bits=min(parameters[6], 180),
        profile=profile,
        step=step,
        length=count + 1,
    )


def bind(proof, cell):
    """Derive the full word from two validated inputs with physical labels."""
    observed = cells.inspect(cell)
    r = proof["arithmetic"]
    require(
        proof["least_labelled_period"] is True
        and proof["status"] == "local_interval_inclusion",
        "Need a verified least period",
    )
    launch, masses = domain(cell["input"])
    for k, (lo, hi) in launch.items():
        a, b = cells.interval(r["root_box"][k])
        require(lo < a <= b < hi, "Release cell must strictly contain the shooting box")
    for larger, smaller in zip(masses, r["mass_box"], strict=True):
        a, b = cells.interval(smaller)
        require(larger[0] <= a <= b <= larger[1], "Mass range mismatch")
    require(len(observed) >= 2, "No crossing guard")
    lo, hi = cells.interval(r["root_box"]["half"])
    require((2 * lo, 2 * hi) == cells.interval(r["full_period"]), "Half period mismatch")
    times = [cells.interval(e["time"]) for e in cell["events"]]
    require(times[-2][1] < lo <= hi < times[-1][0], "No uniform bracket for the next brake")
    require(observed[-1] == observed[-2], "Middle label fails reversal")
    # Reflection about the second brake fixes the first outgoing syzygy.
    # Its time and reduced shape must agree with the last incoming one.
    a, b = times[-2]
    c, d = times[-1]
    require(max(a + c, 2 * lo) <= min(b + d, 2 * hi), "Reflected times disagree")
    for key in ("x", "y", "I"):
        a, b = cells.interval(cell["events"][-2][key])
        c, d = cells.interval(cell["events"][-1][key])
        require(max(a, c) <= min(b, d), "Reflected shapes disagree")
    half = observed[:-1]
    return dict(
        half=half,
        cycle=half + half[::-1],
        guard=observed[-1],
        time_margin=str(min(lo - times[-2][1], times[-1][0] - hi)),
        root_box=r["root_box"],
        mass_box=r["mass_box"],
        spectrum=r["spectrum"]["classification"],
    )


def representations(word, boxes, relabel):
    """Return full cyclic words for fixed labels or mass-preserving permutations.

    Relabelling applies to the observed sequence at fixed masses. If
    symmetric and asymmetric triples coexist, permit a three-valued answer.
    """
    intervals = [cells.interval(a) for a in boxes]
    fixed, possible = set(), set()
    for p in permutations(range(3)):
        if not relabel and p != (0, 1, 2):
            continue
        common = True
        for i, j in enumerate(p):
            a, b = intervals[i]
            c, d = intervals[j]
            if max(a, c) > min(b, d):
                break
            if i != j and not a == b == c == d:
                common = False
        else:
            s = "".join(str(p[int(t) - 1] + 1) for t in word)
            for seq in (s, s[::-1]):
                for i in range(len(seq)):
                    rotated = seq[i:] + seq[:i]
                    possible.add(rotated)
                    if common:
                        fixed.add(rotated)
    return fixed, possible


def decide(result, word, cyclic=False, relabel=False):
    digits(word, 126)
    require(cyclic or not relabel, "Relabelling requires a cyclic query")
    if cyclic:
        lower, upper = representations(result["cycle"], result["mass_box"], relabel)
    else:
        lower = upper = {result["cycle"]}
    return "realized" if word in lower else "excluded" if word not in upper else "unresolved"


def packet(launch, receipt, cell):
    answer = bind(mass.inspect(launch, read(receipt)), cell)
    return dict(
        format=FORMAT,
        credit=CREDIT,
        launch_sha256=digest(launch),
        receipt_sha256=digest(receipt),
        cell=cell,
        result=answer,
    )


def review(launch, receipt, record, fresh=False):
    saved = record["cell"]
    expected = packet(launch, receipt, saved)
    require(
        json.dumps(expected, sort_keys=True, allow_nan=False)
        == json.dumps(record, sort_keys=True, allow_nan=False),
        "Stored assertion differs",
    )
    if fresh:
        current = cells.compute(saved["input"])
        compare(saved, current)
        return packet(launch, receipt, current)["result"]
    return expected["result"]


def examples():
    rows = {}
    for line in (HERE / "orbits.jsonl").read_text().splitlines():
        r = json.loads(line, object_pairs_hook=cells.unique)
        key = r["id"]
        require(key not in rows, "Duplicate orbit")
        rows[key] = r["word_proof"]
    require(
        set(rows) == {"S1", "S2", "S3", "S5", "S6", "S7", "row17", "target", "unequal", "s01"},
        "Incomplete orbit inventory",
    )
    return rows


def example(key, record, fresh):
    launch = EXAMPLES / "inputs" / (key + ".json")
    receipt = EXAMPLES / "proofs" / (key + ".json")
    return review(launch, receipt, record, fresh)


def summary(key, r):
    return [key, r["half"], r["cycle"], r["spectrum"], str(len(r["half"]))]


def compare_words(path, results):
    """Read the seven published numerical words only after interval checking."""
    require(digest(path) == SOURCE_SHA256, "Expected the version 3 data_records.zip")
    with zipfile.ZipFile(path) as reader:
        archive = json.loads(
            reader.read("records/threebody/RESULTS_stable_freefall.json"),
            object_pairs_hook=cells.unique,
        )
    source = archive["orbits"]
    require(len(source) == 7, "Source inventory changed")
    for i, r in enumerate(source, 1):
        key = f"S{i}"
        require(r["name"].startswith(f"FF-{key} "), "Source order")
        launch = read(EXAMPLES / "inputs" / f"{key}.json")
        require(
            all(r[k] == launch[k] for k in ("x", "y", "masses"))
            and Q(r["t_half"]) * 2 == Q(launch["T"]),
            "Source launch differs",
        )
        if key == "S4":
            continue
        require(
            results[key]["half"] == r["syzygy_half_period"]
            and results[key]["cycle"] == r["syzygy_full_period"],
            "Source crossing word differs",
        )
    return len(source) - 1


def query(p):
    p.add_argument("--word", help="Complete word for one least labelled period")
    p.add_argument(
        "--cyclic", action="store_true", help="Allow phase shifts and reading backwards"
    )
    p.add_argument(
        "--relabel",
        action="store_true",
        help="Allow mass-preserving permutations on cyclic words",
    )


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    sub = p.add_subparsers(dest="mode", required=True)
    catalog = sub.add_parser("catalog", help="Check one or all packaged words")
    catalog.add_argument("--case")
    catalog.add_argument("--integrate-events", action="store_true")
    catalog.add_argument(
        "--source",
        type=Path,
        help="Compare the six certified elliptic words with the original data_records.zip",
    )
    query(catalog)
    create = sub.add_parser(
        "create", help="Enclose events around a separate positive-mass proof"
    )
    check = sub.add_parser("check", help="Check an existing word proof")
    for command in (create, check):
        command.add_argument("launch", type=Path)
        command.add_argument("receipt", type=Path)
        query(command)
    create.add_argument(
        "--count",
        type=int,
        required=True,
        help="Proposed number of crossings strictly before the opposite brake",
    )
    create.add_argument("--profile", type=int, choices=[0, 1, 2], default=1)
    create.add_argument("--step", default="0.055")
    create.add_argument("-o", "--output", type=Path, required=True)
    check.add_argument("record", type=Path)
    check.add_argument("--integrate-events", action="store_true")
    args = p.parse_args()
    require(args.cyclic or not args.relabel, "Use --cyclic with --relabel")
    if args.word is not None:
        digits(args.word, 126)
    comparisons = 0
    if args.mode == "catalog":
        require(not args.source or not args.case, "Use --source with the complete catalog")
        rows = examples()
        require(args.case is None or args.case in rows, "Unknown example")
        results = {
            name: example(name, r, args.integrate_events)
            for name, r in rows.items()
            if args.case is None or args.case == name
        }
        if args.source:
            comparisons = compare_words(args.source, results)
        with (HERE / "cycles.csv").open(newline="") as f:
            table = list(csv.reader(f))
        require(
            table[0] == ["case", "half", "cycle", "spectrum", "half_count"]
            and [x[0] for x in table[1:]] == list(rows),
            "Table inventory changed",
        )
        for row in table[1:]:
            if row[0] in results:
                require(summary(row[0], results[row[0]]) == row, "Table entry changed")
    elif args.mode == "create":
        require(not args.output.exists(), "Use a new output path")
        proof = mass.inspect(args.launch, read(args.receipt))
        spec = plan(proof, args.count, args.profile, args.step)
        record = packet(args.launch, args.receipt, cells.compute(spec))
        save(args.output, record)
        results = {"input": record["result"]}
    else:
        results = {
            "input": review(args.launch, args.receipt, read(args.record), args.integrate_events)
        }
    for r in results.values():
        if args.word is not None:
            r.update(answer=decide(r, args.word, args.cyclic, args.relabel))
    print(
        json.dumps(
            dict(
                scope="one unique labelled rest-to-rest root per mass in each shooting box",
                evidence="stored return bounds and fresh events"
                if args.mode == "create" or args.integrate_events
                else "stored return and event bounds",
                query=args.word,
                cyclic=args.cyclic,
                relabel=args.relabel,
                numerical_words_compared=comparisons,
                unresolved_cases=["S4"] if args.mode == "catalog" else [],
                results=results,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, TypeError, IndexError, ArithmeticError, OSError) as exc:
        raise SystemExit(f"No conclusion: {exc}")
