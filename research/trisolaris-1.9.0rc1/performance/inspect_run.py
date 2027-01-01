"""Cross-check stored timings against the atlas inputs. No native calls."""

import argparse
import json
import statistics
from pathlib import Path

from compare import CASES, NAMES, ORDERS, ROOT, cases, digest, summary


def require(condition):
    if not condition:
        raise ValueError("inconsistent benchmark record")


def inspect(folder):
    def read(name):
        return json.loads((folder / name).read_bytes())

    def lines(name):
        return [json.loads(a) for a in (folder / name).read_text().splitlines()]

    metadata = read("settings.json")
    binaries = metadata["executables"]
    require(len(set(binaries.values())) == 3 and set(binaries) == set(NAMES))
    require(
        metadata["orders"] == list(map(list, ORDERS))
        and metadata["cases"] == list(map(list, CASES))
    )
    rows = lines("calls.jsonl")
    workload = list(cases())
    require(len(rows) == len(workload) * len(ORDERS))
    for index, r in enumerate(rows):
        j, i = divmod(index, len(workload))
        key, leg, mode, request = workload[i]
        require(
            (r["case"], r["leg"], r["mode"], r["request"]) == (key, leg, mode, digest(request))
        )
        require(j == r["round"] and tuple(r["order"]) == ORDERS[(i + j) % len(ORDERS)])
        require(set(r["measurements"]) == set(NAMES))
        require(len({a["steps"] for a in r["measurements"].values()}) == 1)
        require(
            all(
                min(a["elapsed_ns"], a["cpu_ns"], a["steps"]) > 0
                for a in r["measurements"].values()
            )
        )
    result = summary(rows)
    require(result == read("summary.json"))
    full = lines("replay.jsonl")
    require(tuple(x["backend"] for x in full) == NAMES + NAMES[::-1])
    key = CASES[0][0]
    expected = digest((ROOT / "atlas/proofs" / (key + ".json.gz")).read_bytes())
    require(len({x["workers"] for x in full}) == 1)
    for a in full:
        require(
            a["record"] == key
            and a["archive_sha256"] == expected
            and a["binary_sha256"] == binaries[a["backend"]]
        )
        require(min(a["workers"], a["cpu_seconds"], a["elapsed_ns"]) > 0)
    print(
        "Verified inputs, order, recorded digests and summaries. Stored observations assumed."
    )
    print("Full replay means in seconds")
    for n in NAMES:
        data = [a for a in full if a["backend"] == n]
        print(
            n,
            "CPU",
            statistics.mean(r["cpu_seconds"] for r in data),
            "wall",
            statistics.mean(r["elapsed_ns"] for r in data) / 1e9,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    inspect(p.parse_args().folder)
