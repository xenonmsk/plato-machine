"""Inverse queries for planar Newtonian triples. Each command has its own domain."""

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DIRECT = {
    "transition": (
        "verification/fourier/locate.py",
        "Bracket the unique crossing mass. Test a period order without a new integration.",
    ),
    "twins": (
        "verification/equal_clock/twins.py",
        "Find two different winding types with the same least period and the same masses.",
    ),
    "theory": (
        "analysis/hypotheses/study.py",
        "Design, predict and score tests of competing action formulas.",
    ),
    "anchor": (
        "verification/anchor/assess.py",
        "Enclose Fourier coefficients of a normalized flight.",
    ),
    "stationary": (
        "verification/j_replay/query.py",
        "Test a zero-momentum mass or winding in the extended branch.",
    ),
    "bridge": (
        "verification/fourier/connect.py",
        "Recompute the analytic comparison using interval flight receipts.",
    ),
    "optimum": (
        "verification/momentum/optimum.py",
        "Maximize time per relative turn at third mass 1/8.",
    ),
    "fixed": (
        "verification/fixed_j/query.py",
        "Test a mass interval and a requested winding at zero momentum.",
    ),
    "fold": (
        "verification/zero_periodic/audit.py",
        "Count symmetric returns in the local figure-eight fold box.",
    ),
    "pair": (
        "verification/clock_crossing/lookup.py",
        "Recover two motions with opposite senses in a verified rectangle.",
    ),
    "census": (
        "verification/momentum/census.py",
        "Count resonant masses by inner turns in a fixed mass interval.",
    ),
    "margin": (
        "verification/momentum/gap.py",
        "Bound momentum away from zero for selected fixed masses.",
    ),
    "generate": (
        "verification/hierarchy/cancel.py",
        "Solve for the cancelling mass given integer windings. Requires native build for new pairs.",
    ),
    "cover": (
        "verification/hierarchy/region.py",
        "Lower bound under a period cap and a thickness cap.",
    ),
}
CATALOGUE = {
    "search": "Filter the 99 stored representatives and solve for scale.",
    "verify": "Replay a saved catalogue query.",
    "check": "Check the catalogue and its source references.",
    "clocks": "Compare the catalogue at fixed energy and fixed absolute angular momentum.",
}


def main(argv):
    ap = argparse.ArgumentParser(
        description=__doc__,
        epilog="Use COMMAND --help for arguments. Exclusions are limited to the named domain. Stored flow enclosures are assumed unless regenerated.",
    )
    actions = ap.add_subparsers(dest="command", metavar="COMMAND")
    for name, desc in CATALOGUE.items():
        actions.add_parser(name, help=desc)
    for name, (_, desc) in DIRECT.items():
        actions.add_parser(name, help=desc)
    if not argv:
        ap.print_help()
        return 0
    name = ap.parse_args(argv[:1]).command
    if name in CATALOGUE:
        dest, opts = "analysis/inverse", argv
    else:
        dest, opts = DIRECT[name][0], argv[1:]
    return subprocess.call([sys.executable, "-B", str(ROOT / dest), *opts])


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
