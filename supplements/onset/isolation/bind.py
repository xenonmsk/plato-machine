"""Bind the exact root, scale and four fixed-time windows to the recorded witness."""

from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import sys


def require(test):
    if not test:
        raise ValueError("witness mismatch")


def check(parent):
    rows = json.loads((parent / "results.json").read_text())
    row = rows[1]
    require(row["case"] == "fourteen" and row["word"] == "21231232321321")
    require(
        row["worker_output_sha256"]
        == hashlib.sha256((parent / "records/fourteen.txt").read_bytes()).hexdigest()
    )
    scale = row["scale"]
    require(scale == 10**30 and 2 * row["kappa"][0] > scale)
    require(row["section"]["reflected_y"] is True)
    centers = [Q(".279684204267553050682304"), Q("1.401141134360257543433852"), 0, 0]
    for key, c in zip(("lambda_interval", "U", "alpha", "beta"), centers, strict=True):
        lo, hi = [Q(z, scale) for z in row["section"][key]]
        require(c - Q(2) ** -76 < lo <= hi < c + Q(2) ** -76)
    t = Q("4.53923776354632")
    h = Q("9.993616085505193")
    for p in row["least_relative_period"]:
        require(Q("4.99") < Q(p, 4 * scale) < Q("4.997"))
        require(abs(Q(p, scale) - 2 * h) < Q(2) ** -45)
    require(2 * h - t + Q(2) ** -32 < Q("15.46"))
    require(Q(row["kappa"][0], scale) > 1 - Q(2000, 4001))
    require(2 * Q("9.69") > Q("1.21") * Q("4.002") ** 2)
    for t, ev in zip(
        ["0", "2.30452475814533", "4.14210243077261", "4.71708664500147"],
        row["events"][:4],
        strict=True,
    ):
        require(
            all(abs(Q(x, scale) - Q(t)) < Q(2) ** -39 for x in ev["time_minus_one"])
        )
    print("Physical root, peak threshold and comparison times bound.")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
