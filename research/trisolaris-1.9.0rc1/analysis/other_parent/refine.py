"""A post-trial test of the rejected q = 8 candidate at trial index 1."""

from __future__ import annotations

import argparse
import gzip
import json
from decimal import Decimal, localcontext
from pathlib import Path

from transfer import HERE, digest, require
from trial import numerical, write

ARCHIVE = HERE / "observations.json.gz"
HASH = "a03b7063757c242f3bf63b3a3303af81511bbfd807cf9dd386b61dac626630aa"


def archive():
    require(digest(ARCHIVE) == HASH, "changed trial collection")
    return json.loads(gzip.decompress(ARCHIVE.read_bytes()))


def refine(out, deep=False):
    api = numerical()
    chosen = next(
        a
        for a in archive()["runs"]
        if a["summary"]["arm"] == "axis" and a["summary"]["trial"] == "secondary"
    )
    row = chosen["trials"][1]
    require(row["index"] == 1 and row["distance"] is None, "not the rejected proposal")
    out.mkdir()
    trace = []
    with localcontext() as c:
        c.prec = 100
        try:
            x, y, T = api.stage(tuple(map(Decimal, row["z"])), "wide", 8, "1e-44", trace)
            if deep:
                x, y, T = api.stage((x, y, T), "deep", 5, "1e-60", trace)
        finally:
            write(out / "corrections.json", trace)
        write(out / "launch.json", dict(x=x, y=y, T=T, masses=list(api.MASSES), G=1))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--deep", action="store_true", help="add a 260-bit numerical correction")
    args = cli.parse_args()
    refine(args.out, args.deep)
