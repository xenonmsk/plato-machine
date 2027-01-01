"""Command-line interface. Standard output contains JSON Lines only."""

from __future__ import annotations

import argparse
import json
import math
import sys
from contextlib import nullcontext
from itertools import chain
from pathlib import Path

from . import BuildError, bootstrap, diagnostics, discovery, generate, search
from .seeds import analyze_seed, generate_from_seed

CREDIT = "AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2"


def _object(items):
    record = dict(items)
    if len(record) != len(items):
        raise ValueError("Duplicate field in JSON object.")
    return record


def _finite(value):
    x = float(value)
    if not math.isfinite(x):
        raise ValueError("Non-finite JSON number.")
    return x


def _read(text):
    obj = json.loads(
        text, object_pairs_hook=_object, parse_constant=_finite, parse_float=_finite
    )
    if not isinstance(obj, dict):
        raise ValueError("Expected a JSON object.")
    return obj


def _records(path):
    """Stream JSON Lines. Also accept one indented object."""
    with path.open(encoding="utf-8") as source:
        first = next((line for line in source if line.strip()), None)
        if first is None:
            raise ValueError("Empty input.")
        try:
            record = _read(first)
        except json.JSONDecodeError:
            record = _read(first + source.read())
        yield record
        for line in source:
            if line.strip():
                yield _read(line)


def _single(path):
    return _read(path.read_text(encoding="utf-8"))


def _run(args):
    if args.command == "generate":
        if args.seed is None:
            if args.sign != 1:
                raise ValueError("Use --seed for signed predictions.")
            yield generate(args.m, args.ell, workers=args.workers, ordered=args.ordered)
        else:
            if args.ordered:
                raise ValueError("Ordered continuation is for the built-in family only.")
            yield generate_from_seed(
                _single(args.seed), args.m, args.ell, sign=args.sign, workers=args.workers
            )
    elif args.command == "search":
        yield from search(args.max_m, limit=args.limit, workers=args.workers)
    elif args.command == "prepare":
        yield diagnostics.prepare_candidate(_single(args.input))
    elif args.command == "to-seed":
        yield diagnostics.euler_seed(_single(args.input))
    else:
        for index, record in enumerate(_records(args.input), 1):
            if args.command == "analyze":
                report = analyze_seed(record, workers=args.workers)
            else:
                report = diagnostics.verify_orbit(record)
            report.setdefault("status", "numerical")
            report["input_index"] = index
            if type(record.get("id")) in (int, str):
                report["id"] = record["id"]
            yield report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="trisolaris",
        epilog=CREDIT,
        description="Explore and check planar equal-mass three-body orbits.",
    )
    output = argparse.ArgumentParser(add_help=False)
    output.add_argument("-o", "--output", type=Path, help="New JSONL file. Default is stdout.")
    common = argparse.ArgumentParser(add_help=False, parents=[output])
    common.add_argument("--workers", type=int, default=1, help="Flight threads (1-64).")
    commands = parser.add_subparsers(dest="command", required=True)
    for command, help_text in (
        ("analyze", "Screen Euler seeds numerically for local continuation."),
        ("verify", "Check supplied trajectories or starts numerically with DOP853."),
        ("prepare", "Convert one compatible start to a shooting candidate."),
        ("to-seed", "Recover an Euler seed from one compatible start."),
    ):
        sub = commands.add_parser(
            command,
            parents=[common if command == "analyze" else output],
            help=help_text,
            epilog=CREDIT,
        )
        sub.add_argument(
            "input",
            type=Path,
            help="Input JSON or JSONL."
            if command in ("analyze", "verify")
            else "One input JSON object.",
        )
    one = commands.add_parser(
        "generate",
        parents=[common],
        epilog=CREDIT,
        help="Compute a single phase pair.",
    )
    one.add_argument("m", type=int, help="Number of Euler nodes.")
    one.add_argument("ell", type=int, help="Phase numerator, coprime to m.")
    one.add_argument(
        "--ordered",
        action="store_true",
        help="Rebuild earlier continuation fits before selecting a built-in pair.",
    )
    one.add_argument("--seed", type=Path, help="Euler JSON object with vx, vy and T.")
    one.add_argument(
        "--sign", type=int, choices=(-1, 1), default=1, help="Initial amplitude sign."
    )
    scan = commands.add_parser(
        "search",
        parents=[common],
        epilog=CREDIT,
        help="Scan reduced phase pairs.",
    )
    scan.add_argument("--max-m", type=int, required=True, help="Upper bound for m, inclusive.")
    scan.add_argument("--limit", type=int, default=3, help="Maximum number of successes.")
    bootstrap.add_command(commands)
    discovery.add_command(commands)
    args = parser.parse_args(argv)
    try:
        if args.command == "bootstrap":
            return bootstrap.run(args)
        if args.command == "discover":
            return discovery.run(args)
        if args.output and args.output.exists():
            raise FileExistsError(f"Output already exists: {args.output}")
        records = _run(args)
        # Avoid creating an empty file if there is no successful record.
        first = next(records, None)
        if first is None:
            print("No converged candidate in the requested range.", file=sys.stderr)
            return 1
        target = (
            args.output.open("x", encoding="utf-8") if args.output else nullcontext(sys.stdout)
        )
        failed = False
        with target as out:
            for row in chain([first], records):
                print(json.dumps(row, allow_nan=False), file=out, flush=True)
                if args.command == "verify":
                    failed |= not row["passed"]
                elif args.command == "analyze":
                    failed |= not row["eligible"]
        return int(failed)
    except (OSError, ValueError, ArithmeticError, BuildError) as exc:
        print(f"trisolaris: {exc}", file=sys.stderr)
        return 1
