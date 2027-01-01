"""Realize or exclude a labelled prefix in a closed square of triangles at rest."""

from __future__ import annotations

import argparse
import json
from itertools import product
from pathlib import Path

from word_bounds import CREDIT, Q, cells, compare, decimal, digits, read, require, save

FORMAT = "trisolaris.prefix-cover.v1"
YES, NO, MAYBE = "realized", "excluded", "unresolved"


def validate(query):
    require(set(query) == {"word", "cell", "deadline", "depth", "budget"}, "Query schema")
    size = len(digits(query["word"], 64))
    spec = query["cell"]
    cells.arguments(spec)
    require(spec["length"] == size, "Event count differs from query")
    depth, budget = query["depth"], query["budget"]
    require(
        type(depth) is int and 0 <= depth <= 6 and spec["bits"] + depth <= 180, "Depth limit"
    )
    require(type(budget) is int and 1 <= budget <= 8192, "Budget limit")
    if query["deadline"] is not None:
        require(cells.rational(query["deadline"]) > 0, "Deadline must be positive")
    if depth:
        places = max(spec["bits"] + depth, 120)
        require(
            places <= 130
            and all((Q(spec[k]) * 10**places).denominator == 1 for k in ("x", "y")),
            "Use centres exact on a supported decimal grid for subdivision",
        )


def children(spec, remaining):
    # All four children use the parent's entire mass domain.
    b = spec["bits"] + 1
    h = Q(1, 1 << b)
    places = max(b + remaining - 1, 120)
    for i, j in product((-1, 1), repeat=2):
        x, y = Q(spec["x"]) + i * h, Q(spec["y"]) + j * h
        child = dict(spec, x=decimal(x, places), y=decimal(y, places), bits=b)
        require(Q(child["x"]) == x and Q(child["y"]) == y, "Child centre rounding")
        cells.arguments(child)
        yield child


def verdict(query, record):
    word = cells.inspect(record)
    if not query["word"].startswith(word):
        return NO
    complete = word == query["word"]
    if query["deadline"] is not None:
        end = cells.rational(query["deadline"])
        lo, hi = cells.interval(record["events"][-1]["time"])
        if lo > end:
            return NO
        if hi > end:
            return MAYBE
    return YES if complete else MAYBE


def build(query):
    validate(query)
    require(cells.BINARY.is_file(), "Build the Arb syzygy verifier")
    attempts = 0

    def visit(spec, remaining):
        nonlocal attempts
        # If a long integration fails, a shorter prefix can still exclude.
        # No conclusion is ever inferred from an unsuccessful integration.
        failure = "budget"
        for length in dict.fromkeys((spec["length"], 1)):
            if attempts == query["budget"]:
                break
            attempts += 1
            try:
                cell = cells.compute(dict(spec, length=length))
            except ValueError as e:
                if not str(e).startswith("inconclusive:"):
                    raise
                failure = "interval"
                continue
            if verdict(query, cell) != MAYBE:
                return dict(record=cell)
            failure = "deadline"
            break
        if remaining and attempts < query["budget"]:
            return dict(children=[visit(s, remaining - 1) for s in children(spec, remaining)])
        return dict(unresolved=failure)

    tree = visit(query["cell"], query["depth"])
    return dict(
        format=FORMAT, credit=CREDIT, query=query, tree=tree, summary=derive(query, tree)
    )


def derive(query, tree, fresh=False):
    validate(query)
    counts = {YES: 0, NO: 0, MAYBE: 0}
    weights = {YES: Q(0), NO: Q(0), MAYBE: Q(0)}
    positive = None
    records = 0

    def walk(node, spec, remaining, weight):
        nonlocal records, positive
        require(type(node) is dict, "Wrong proof node")
        if set(node) == {"children"}:
            values = node["children"]
            require(
                remaining > 0 and type(values) is list and len(values) == 4, "Incomplete cover"
            )
            for child, box in zip(values, children(spec, remaining), strict=True):
                walk(child, box, remaining - 1, weight / 4)
            return
        if set(node) == {"record"}:
            old = node["record"]
            records += 1
            require(records <= query["budget"], "Too many evidence cells")
            n = old["input"]["length"]
            require(
                n in (1, spec["length"]) and old["input"] == dict(spec, length=n),
                "Cell not anchored to query",
            )
            state = verdict(query, old)
            require(state != MAYBE, "No strict decision")
            if fresh:
                current = cells.compute(old["input"])
                compare(old, current)
                require(state == verdict(query, current), "Decision failed on reintegration")
        else:
            require(
                set(node) == {"unresolved"}
                and node["unresolved"] in ("budget", "interval", "deadline"),
                "Invalid open leaf",
            )
            state = MAYBE
        counts[state] += 1
        weights[state] += weight
        if state == YES and positive is None:
            positive = spec

    walk(tree, query["cell"], query["depth"], Q(1))
    require(sum(weights.values()) == 1, "Coverage arithmetic")
    # For every fixed mass in the product the true area fraction lies between
    # these two rational numbers. Closed children overlap only on null edges.
    return dict(
        answer=YES if counts[YES] else MAYBE if counts[MAYBE] else NO,
        leaves=counts,
        relative_area=[str(weights[YES]), str(1 - weights[NO])],
        witness_cell=positive,
    )


def review(record, fresh=False):
    require(
        set(record) == {"format", "credit", "query", "tree", "summary"}
        and record["format"] == FORMAT
        and record["credit"] == CREDIT,
        "Unexpected cover format",
    )
    result = derive(record["query"], record["tree"], fresh)
    require(
        json.dumps(result, sort_keys=True, allow_nan=False)
        == json.dumps(record["summary"], sort_keys=True, allow_nan=False),
        "Summary differs",
    )
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    commands = p.add_subparsers(required=True, dest="mode")
    solve = commands.add_parser(
        "solve", help="Search for a prefix with optional physical deadline"
    )
    solve.add_argument("word")
    solve.add_argument("x")
    solve.add_argument("y")
    solve.add_argument("--masses", nargs=3, default=["1", "1", "1"])
    solve.add_argument("--bits", type=int, default=48, help="Coordinate half-width 2^-bits")
    solve.add_argument(
        "--mass-bits",
        type=int,
        default=0,
        help="A positive exponent gives independent radii 2^-mass_bits",
    )
    solve.add_argument("--deadline", help="Last requested event at or before this time")
    solve.add_argument("--step", default="0.055")
    solve.add_argument("--profile", type=int, choices=[0, 1, 2], default=0)
    solve.add_argument("--depth", type=int, default=0)
    solve.add_argument("--budget", type=int, default=16, help="Maximum number of native calls")
    solve.add_argument("-o", "--output", type=Path, required=True)
    check = commands.add_parser("check")
    check.add_argument("record", type=Path)
    check.add_argument(
        "--integrate", action="store_true", help="Recompute all decisive event cells"
    )
    a = p.parse_args()
    if a.mode == "solve":
        require(not a.output.exists(), "Use a new output path")
        spec = dict(
            x=a.x,
            y=a.y,
            masses=a.masses,
            bits=a.bits,
            mass_bits=a.mass_bits,
            length=len(a.word),
            profile=a.profile,
            step=a.step,
        )
        query = dict(
            word=a.word, cell=spec, deadline=a.deadline, budget=a.budget, depth=a.depth
        )
        record = build(query)
        answer = review(record)
        save(a.output, record)
        source = "fresh event bounds"
    else:
        record = read(a.record)
        answer = review(record, a.integrate)
        source = "fresh decisive event bounds" if a.integrate else "stored event bounds"
    print(json.dumps(dict(evidence=source, query=record["query"], summary=answer), indent=2))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, TypeError, IndexError, ArithmeticError, OSError) as exc:
        raise SystemExit(f"No conclusion: {exc}")
