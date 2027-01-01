"""Check complete crossing and marker sequences of an enclosed S2 return."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

from events import BASE, HERE, PARENT, check, read, require, sha, winding
from prove import inspect as inspect_mass
from prove import read_release

sys.path.insert(0, str(HERE.parent / "return_proof"))
import proof as solver  # noqa: E402

SOURCE = BASE / "inputs/S2.json"
WORKER = HERE / "build/trace"
CONTROL = HERE / "comparisons"
PROFILES = {"parent": [91, 0, 191, 44, 26, ".062"], "daughter": [116, 0, 240, 55, 35, ".055"]}


def parent_inputs():
    original = inspect_mass(SOURCE, read(PARENT))
    inspect_mass(SOURCE, read(BASE / "proofs/S2.json"))
    return original


def independent_log(launch, parent, mass_bits=0):
    settings = list(PROFILES["parent" if parent else "daughter"])
    settings[1] = mass_bits
    params, before = read_release(launch)
    require(WORKER.is_file(), "build the all-Arb worker first")
    p = subprocess.run(
        [WORKER, *map(str, params), *map(str, settings)], text=True, capture_output=True
    )
    require(p.returncode == 0, p.stderr.strip() or "all-Arb pass failed")
    require(sha(launch.read_bytes()) == before, "launch changed during replay")
    return p.stdout


def compare(first, second):
    for key in ("patch", "word", "half_blocks", "least_marked_period", "chi", "scale"):
        require(first[key] == second[key], "different itinerary or clock")

    def common(a, b):
        require(max(a[0], b[0]) <= min(a[1], b[1]), "disjoint time, state, or derivative")

    for kind in ("marks", "syzygies", "dilation_zeros"):
        for a, b in zip(first[kind], second[kind], strict=True):
            common(a["time"], b["time"])
            if kind == "marks":
                require(a["orientation"] == b["orientation"], "different reflections")
                for sa, sb in zip(a["chart"], b["chart"], strict=True):
                    common(sa, sb)
            elif kind == "syzygies":
                require(a["middle"] == b["middle"], "different labels")
                common(a["derivative"], b["derivative"])
            else:
                require(a["mark"] == b["mark"], "different section visits")
                common(a["slope"], b["slope"])
            if kind != "dilation_zeros":
                common(a["normalized_time"], b["normalized_time"])
    if first["chi"] == 1:
        a, b = winding(first), winding(second)
        require(a["winding"] == b["winding"], "different lift")
        for u, v in zip(a["modes"], b["modes"], strict=True):
            for x, y in zip(
                u["deviation_from_parent"], v["deviation_from_parent"], strict=True
            ):
                common(x, y)


def review(launch, receipt, parent=False, *, control=None, fresh=False):
    original = parent_inputs()
    if receipt:
        proof = solver.inspect(launch, read(receipt))
        s = check(proof["event_log"], proof, parent=parent)
        require(s["steps"] == proof["counts"]["steps"], "wrong time grid")
    else:
        require(
            parent and sha(launch.read_bytes()) == original["input_sha256"],
            "missing return receipt",
        )
        proof = original
        s = check(
            (CONTROL / "parent-box.txt").read_text(), proof, parent=True, control_bits=310
        )
    if not parent:
        s["mode_lift"] = winding(s)
    s["launch_sha256"] = proof["input_sha256"]
    s["receipt_sha256"] = sha((receipt if receipt else PARENT).read_bytes())
    if control:
        c = check(control.read_text(), proof, parent=parent, control_bits=0)
        compare(s, c)
        s["fixed_mass_control_sha256"] = sha(control.read_bytes())
    if fresh:
        mb = s["mass_bits"]
        c = check(independent_log(launch, parent, mb), proof, parent=parent, control_bits=mb)
        compare(s, c)
    return s


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("launch", type=Path, nargs="?", default=SOURCE)
    cli.add_argument("receipt", type=Path, nargs="?")
    cli.add_argument("--parent", action="store_true")
    cli.add_argument(
        "--control", type=Path, help="path to an additional raw fixed-mass all-Arb event log"
    )
    cli.add_argument(
        "--integrate", action="store_true", help="run an extra all-Arb event flight"
    )
    cli.add_argument("--q", type=int, help="require this least marked period")
    cli.add_argument("--word", help="require this raw word over the full physical period")
    cli.add_argument("-o", "--output", type=Path)
    a = cli.parse_args()
    if a.output:
        require(not a.output.exists(), "use a new output file")
    result = review(
        a.launch, a.receipt, a.parent or a.receipt is None, control=a.control, fresh=a.integrate
    )
    if a.q is not None:
        require(result["least_marked_period"] == a.q, "wrong q")
    if a.word is not None:
        require(result["word"] == a.word, "wrong word")
    if a.output:
        with a.output.open("x") as f:
            print(json.dumps(result, indent=2, allow_nan=False), file=f)
    print(
        "Extra all-Arb event flight passed. Stored root assumed."
        if a.integrate
        else "Stored flow and event bounds assumed. No integration."
    )
    keys = ("word", "least_marked_period", "chi", "half_blocks")
    summary = {k: result[k] for k in keys}
    if "mode_lift" in result:
        summary["winding"] = result["mode_lift"]["winding"]
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ArithmeticError, ValueError, KeyError, TypeError, IndexError) as e:
        raise SystemExit("Event review unresolved: " + str(e))
