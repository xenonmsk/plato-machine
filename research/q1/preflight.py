"""Lightweight integrity, normalization, symbolic and arithmetic tests.

Run python3 -IB preflight.py using Python 3.9 or later.
The interval integrations have their own commands in README.md.
"""
from fractions import Fraction as Q
import hashlib
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent


def require(test, message):
    if not test:
        raise RuntimeError(message)


def verify_manifest(file):
    seen = set()
    for line in file.read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        member = file.parent / name
        require(member.resolve().is_relative_to(file.parent), name)
        require(member.is_file() and name not in seen, name)
        require(hashlib.sha256(member.read_bytes()).hexdigest() == expected,
                f"Content changed: {name}")
        seen.add(name)
    require(seen, f"No checksums in {file.name}")
    return seen


def check_contents():
    inventory = verify_manifest(ROOT / "SHA256SUMS")
    for part in ("first", "second", "flights"):
        names = verify_manifest(ROOT / part / "SHA256SUMS")
        covered = {part + "/" + n for n in names}
        require(covered <= inventory, f"Unlisted data in {part}")
        if part == "flights":
            require(len(names) == 14 and len([k for k in names if k.startswith("data/")]) == 8,
                    "Incomplete flight data")
    print(f"Integrity checks passed for {len(inventory)} files.", flush=True)


def check_clocks():
    # Appendix B of Hristov et al. with masses 1 and energy -1.
    cut_squared = Q("14.52")**2 * Q(243, 8)
    require(Q("80.0248")**2 < cut_squared < Q("80.0249")**2,
            "Crossing-time conversion failed")
    require((4 * Q("18.835"))**2 < cut_squared < (5 * Q("18.8344"))**2,
            "Wrong side of the survey cutoff")
    print("Survey conversion passed at 28 and 35 syzygies.", flush=True)


def compare_profiles():
    # This compares the supplied observations only. No new trajectory is run.
    for mode in ("default", "alternate"):
        left, right = [(ROOT / "flights" / "replay" / (tag + mode + ".txt"))
                       .read_text(encoding="utf-8").splitlines()
                       for tag in ("", "gnu-")]
        require("clang" in left[0] and "g++" in right[0], mode)
        for rows in (left, right):
            require(("-DFLIGHT_NEXTAFTER" in rows[1]) == (mode == "alternate"), mode)
            require(rows[-1] == "eight-flight replay passed", mode)
            require(sum("rejected " in row for row in rows) == 37, mode)
            require("sheets 8 tubes 15616 rows 40 signs 80 spectrum pairs 4" in rows, mode)
        require(left[2:] == right[2:], f"Transcript mismatch in {mode}")
        print(f"Archived {mode} calculations agree after the two compiler lines.", flush=True)


def main():
    require(sys.version_info >= (3, 9) and __debug__, "Use Python 3.9+ without -O")
    check_contents()
    check_clocks()
    compare_profiles()
    for part in ("first", "second"):
        subprocess.run([sys.executable, "-IB", "checks.py"], cwd=ROOT / part, check=True)
    print("Arithmetic and symbolic preflight passed. Flight integration was not run.")


if __name__ == "__main__":
    main()
