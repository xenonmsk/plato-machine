"""Recount the small paired search experiment from its published ledger."""
import csv
from fractions import Fraction
from pathlib import Path

rows = list(csv.DictReader(Path(__file__).with_name("benchmark.csv").open()))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def assess(group, size, seconds):
    arms = ("ordinary", "regularized")
    seen = {k: {} for k in arms}
    for r in rows:
        if r["group"] != group:
            continue
        i = int(r["row"])
        d = seen[r["arm"]]
        check(i not in d, "duplicate entry")
        d[i] = r
        check(int(r["cap"]) == 10**9 * seconds, "wrong cap")
        check(0 < int(r["used"]) <= int(r["cap"]), "CPU limit")
        check(r["status"] in {
            "no_phase", "screen_reject", "flight_reject", "reject", "numerical"
        }, "unknown status")
        if r["status"] == "numerical":
            check(Fraction(0) <= Fraction(r["residual"]) < Fraction("2e-9"), "residual")
            check(Fraction(0) <= Fraction(r["step"]) < Fraction("1e-8"), "correction")
            check(120 < Fraction(r["Tstar"]) <= 4096, "normalized period")
            check(int(r["changed_words"]) >= 0, "sampled word diagnostic")
    check(len(seen[arms[0]]) == size, "wrong group size")
    check(seen[arms[0]].keys() == seen[arms[1]].keys(), "unpaired families")
    for arm, records in seen.items():
        success = [r for r in records.values() if r["status"] == "numerical"]
        unchanged = [r["row"] for r in success if int(r["changed_words"]) == 0]
        time = sum(int(r["used"]) for r in records.values()) / 1e9
        print(f"{group} {arm}: {len(success)}/{size}, {time:.3f} CPU seconds, "
              f"unchanged quarter words {unchanged}")


if __name__ == "__main__":
    check(len(rows) == 64, "unexpected ledger length")
    assess("fresh", 4, 150)
    assess("guard", 28, 60)
