"""Check the adapted S1–S7 inputs against Maissouradze's data_records.zip.

Use the exact Zenodo v3 archive identified in examples/README.md.
This reads three data files from the archive without extraction.
"""

import argparse
import hashlib
import json
import re
import zipfile
from fractions import Fraction as Q
from pathlib import Path

from prove import CREDIT, read_release, require

from tests import REFERENCE, ROOT

SOURCE = "effd39908b692c327f18d1614d2d4878d957b09326af9b9dbeef37f0693688a9"


def check(archive):
    digest = hashlib.sha256()
    with archive.open("rb") as f:
        while chunk := f.read(2**16):
            digest.update(chunk)
    require(digest.hexdigest() == SOURCE, "Expected Zenodo 24693035 data_records.zip")
    with zipfile.ZipFile(archive) as z:
        table = z.read("papers/threebody/ics.tex").decode("ascii")
        summary = z.read("papers/threebody/summary.tex").decode("ascii")
        orbits = json.loads(z.read("records/threebody/RESULTS_stable_freefall.json"))["orbits"]
    parts = re.split(r"(?m)^S", table)[1:]
    seen = set()
    for part, line, orbit in zip(parts, summary.splitlines(), orbits, strict=True):
        code = "S" + part[0]
        values, _ = read_release(ROOT / "inputs" / f"{code}.json")
        x, y, t, *m = values
        sx, sy, half = re.findall(r"texttt\{([0-9.]+)\}", part)
        ordered = re.search(r"\(([^)]+)\)", part)[1].split(", ")
        require(
            [x, y, m] == [sx, sy, ordered] and Q(t) == 2 * Q(half),
            "Different launch or half-time",
        )
        require(
            [x, y, m, half] == [orbit["x"], orbit["y"], orbit["masses"], orbit["t_half"]],
            "Archive formats disagree",
        )
        expected = Q("1e-39") if code in {"S3", "S6", "S7"} else 0
        require(Q(t) - Q(orbit["T"]) == expected, "Unexpected rounding difference")
        fields = [s.strip() for s in line.split("&")]
        rounded = tuple(sorted(fields[4:6], key=Q))
        require(fields[0] == code and rounded == REFERENCE[code], "Different reference indices")
        seen.add(code)
    require(seen == set(REFERENCE), "Missing row")
    print("Verified all seven adapted launches and rounded reference index pairs.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    cli.add_argument("archive", type=Path)
    try:
        check(cli.parse_args().archive)
    except (OSError, ValueError) as exc:
        raise SystemExit(str(exc))
