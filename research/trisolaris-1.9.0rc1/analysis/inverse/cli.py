"""Search the finite physical catalogue and check saved answers offline."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from catalogue import COUNTS, PINS, catalogue, require
from clocks import replay
from search import parse, search, summary


def unique(pairs):
    result = {}
    for key, v in pairs:
        require(key not in result, "duplicate JSON key")
        result[key] = v
    return result


def encode(value):
    return json.dumps(value, sort_keys=True, allow_nan=False, separators=(",", ":"))


def verify(rows, raw, expected=None):
    # Do not execute or open any path supplied in an archived report.
    obj = json.loads(raw, object_pairs_hook=unique)
    require(isinstance(obj, dict), "report must be an object")
    request = obj["query"]
    if expected is not None:
        require(encode(request) == encode(expected), "query differs from requested settings")
    checked = search(rows, request)
    require(encode(checked) == encode(obj), "result differs from deterministic replay")
    return checked


def cli(argv):
    ap = argparse.ArgumentParser(
        description=__doc__,
        prog="python analysis/inverse",
        epilog="Run search --help for filters and scale fitting. Run verify FILE with filters to bind the original query.",
    )
    ap.add_argument("command", choices=["search", "verify", "check", "clocks"])
    if not argv:
        ap.print_help()
        return
    cmd = ap.parse_args(argv[:1]).command
    args = argv[1:]
    if cmd == "clocks":
        require(not args, "clocks takes no arguments")
        replay()
        return
    if cmd == "check":
        require(not args, "check takes no arguments")
        rows = catalogue()
        print(f"{len(PINS)} input digests and {len(rows)} physical records checked.")
        for key, n in COUNTS.items():
            print(key, n)
        print("Stored flow and spectral bounds assumed. No integration.")
        return
    if cmd == "verify":
        require(args, "expected verify FILE [original filters]")
        expected = None
        if args[1:]:
            expected, path, as_json = parse(args[1:])
            require(not path and not as_json, "verify accepts only original filters")
        report = verify(catalogue(), Path(args[0]).read_bytes(), expected)
        print("Restored the saved selection, enclosures and evidence references.")
        print(encode(report["summary"]))
        return
    request, path, as_json = parse(args)
    report = search(catalogue(), request)
    if path:
        data = json.dumps(report, indent=2, allow_nan=False) + "\n"
        with Path(path).open("x", encoding="utf-8") as f:
            f.write(data)
    if as_json:
        print(encode(report))
    else:
        summary(report)
        if path:
            print("Saved", path)


def main():
    try:
        cli(sys.argv[1:])
    except (
        ValueError,
        KeyError,
        TypeError,
        ArithmeticError,
        OSError,
        IndexError,
        RecursionError,
    ) as error:
        print(f"Cannot verify query: {error}", file=sys.stderr)
        return 2
    return 0
