"""Paired follow-up to the finalizer test under varying machine load.

Execute each integration twice per build in counterbalanced order on one
thread. Time only the individual calls. This diagnostic is not the latency of
a complete confirmation and does not replace the original two-worker test.
"""

import argparse
import hashlib
import importlib.util
import json
import time
from pathlib import Path

import methods
from confirmation_cost import HERE, digest


def implementation(name, folder):
    spec = importlib.util.spec_from_file_location(name, HERE / "methods.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.BUILD = folder.resolve()
    for bits in (128, 256):
        module.engine(bits)
    return module


def totals(rows):
    def stats(subset):
        cpu = {}
        elapsed = {}
        for build in ("previous", "current"):
            records = [q for r in subset for q in r["calls"] if q["build"] == build]
            cpu[build] = sum(r["thread_ns"] for r in records) / 1e9
            elapsed[build] = sum(r["elapsed_ns"] for r in records) / 1e9
        return dict(
            inputs=len(subset),
            thread_s=cpu,
            elapsed_s=elapsed,
            thread_ratio=cpu["previous"] / cpu["current"],
            elapsed_ratio=elapsed["previous"] / elapsed["current"],
        )

    groups = {
        k: [r for r in rows if (r["bits"], r["derivative"]) == k]
        for k in sorted({(r["bits"], r["derivative"]) for r in rows})
    }
    return dict(
        all=stats(rows),
        by_call={
            f"{bits}-{'variations' if der else 'state'}": stats(v)
            for (bits, der), v in groups.items()
        },
    )


def run(previous, current):
    engines = {
        k: implementation(k, d) for k, d in (("previous", previous), ("current", current))
    }
    builds = {
        k: {str(b): digest(v.BUILD / f"flow{b}.so") for b in (128, 256)}
        for k, v in engines.items()
    }
    flight = methods.call
    rows = []

    def paired(x, y, t, mode, derivative=False, peak=0, bits=128, factor=None):
        answer = None
        measurements = []
        sequence = ["previous", "current", "current", "previous"]
        if len(rows) % 2:
            sequence = ["current", "previous", "previous", "current"]
        for name in sequence:
            module = engines[name]
            start = time.monotonic_ns()
            cpu = time.thread_time_ns()
            try:
                result = module.call(x, y, t, mode, derivative, peak, bits, factor)
            except module.Rejected as e:
                result = str(e)
            used = time.thread_time_ns() - cpu
            duration = time.monotonic_ns() - start
            if answer is not None and answer != result:
                raise ValueError("Paired call failed numerical equivalence")
            answer = result
            measurements.append(dict(build=name, thread_ns=used, elapsed_ns=duration))
        rows.append(
            dict(
                bits=bits,
                derivative=derivative,
                mode=mode,
                sha256=hashlib.sha256(str(answer).encode()).hexdigest(),
                calls=measurements,
            )
        )
        if isinstance(answer, str):
            raise methods.Rejected(answer)
        return answer

    outcomes = []
    fixture = HERE / "confirmation-inputs.json"
    methods.call = paired
    try:
        for point in json.loads(fixture.read_bytes()):
            try:
                outcomes.append(methods.final(point))
            except methods.Rejected as exc:
                outcomes.append(str(exc))
    finally:
        methods.call = flight
    if (
        outcomes[0] != "capacity"
        or len(outcomes) != 4
        or not all(isinstance(a, dict) for a in outcomes[1:])
    ):
        raise ValueError("Unexpected fixture result")
    return dict(
        summary=totals(rows),
        fixture=digest(fixture),
        builds=builds,
        outcomes=outcomes,
        rows=rows,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("previous", type=Path)
    p.add_argument("current", type=Path)
    opt = p.parse_args()
    print(json.dumps(run(opt.previous, opt.current), indent=2, allow_nan=False))
