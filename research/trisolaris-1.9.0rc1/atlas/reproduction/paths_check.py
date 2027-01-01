"""Check source links, compressed path structure, brakes and all joins offline.

The preview file is parsed as data. This check does not integrate a trajectory.
"""

import argparse
import base64
import csv
import hashlib
import json
import math
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def require(value, message):
    if not value:
        raise ValueError(message)


def unique(items):
    result = dict(items)
    require(len(result) == len(items), "Duplicate JSON key")
    return result


def load(path):
    text = path.read_text().strip()
    prefix = "window.orbitPaths = "
    require(text.startswith(prefix) and text.endswith(";"), "Missing path assignment")
    return json.loads(text[len(prefix) : -1], object_pairs_hook=unique)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def segments(item, count):
    """Decode the endpoints of every leg and validate the quantization range."""
    x0, y0, x1, y1 = item["bounds"]
    size = max(x1 - x0, y1 - y0)
    require(x1 > x0 and y1 > y0 and math.isfinite(size), "Invalid extent")
    step = size / 65535
    # Each coordinate rounds to within half a grid interval. Leave
    # additional slack for the binary64 frame conversion.
    error = math.sqrt(0.5) * step + size * 1e-12
    raw = base64.b64decode(item["data"], validate=True)
    require(sha(raw) == item["geometry"], "Changed geometry payload")
    starts = [[] for _ in range(count)]
    ends = [[] for _ in range(count)]
    offset = 0
    points = 0

    def point(at):
        x, y = struct.unpack_from("<HH", raw, at)
        return complex(x0 + x * step, y0 + y * step)

    for _ in range(3):
        for start, end in zip(starts, ends, strict=True):
            (n,) = struct.unpack_from("<H", raw, offset)
            offset += 2
            require(2 <= n <= 24001 and offset + 4 * n <= len(raw), "Invalid subpath")
            start.append(point(offset))
            end.append(point(offset + 4 * (n - 1)))
            for x, y in struct.iter_unpack("<HH", memoryview(raw)[offset : offset + 4 * n]):
                require(
                    x * step <= x1 - x0 + error and y * step <= y1 - y0 + error,
                    "Coordinate outside bounds",
                )
            offset += 4 * n
            points += n
    require(
        offset == len(raw) and points == item["vertices"] and points <= 3 * item["samples"],
        "Invalid path length",
    )
    return starts, ends, error


def gap(a, b):
    errors = [abs(p - q) for p, q in zip(a, b, strict=True)]
    require(all(math.isfinite(value) for value in errors), "Invalid endpoint")
    return max(errors)


def check_record(item, candidate, row, control, tolerance):
    key = row["id"]
    raw = json.loads(candidate)
    m = raw["m"]
    require(
        key == raw["id"] == control["id"] and m == int(row["m"]) and 1 <= m <= 512,
        "Wrong candidate",
    )
    require(
        sha(candidate) == control["sha256"] == item["source"]
        and control["numerical_pass"] is True
        and not control["reasons"],
        "Shooting data changed",
    )
    require(
        0 <= item["max_error"] < tolerance + 1.1e-5
        and math.isfinite(item["clearance"])
        and item["clearance"] >= 1e-7,
        "Invalid sampling metadata",
    )
    for name in ("joint_position", "joint_velocity", "brake_speed", "start_gap", "end_gap"):
        require(0 <= item[name] <= 3e-7, "Excess residual")
    starts, ends, delta = segments(item, 2 * m)
    require(
        all(type(i) is int for i in item["order"]) and sorted(item["order"]) == [1, 2, 3],
        "Wrong label order",
    )
    order = [n - 1 for n in item["order"]]

    def coords(name):
        return [complex(*map(float, raw[name][i])) for i in order]

    require(
        math.isclose(float(raw["Ts"]), float(row["T_star"]), rel_tol=1e-7),
        "Different preview period",
    )
    first = coords("q0")
    edge = first[1] - first[0]
    mid = (first[1] + first[0]) / 2
    base = abs(edge)
    require(base > 0, "Zero base")
    reflect = ((first[2] - mid) / edge).imag < 0

    def normalized(q):
        z = [(v - mid) / edge for v in q]
        return [v.conjugate() for v in z] if reflect else z

    reference = [-0.5, 0.5, complex(float(row["x"]), float(row["y"]))]
    require(gap(starts[0], reference) <= delta + 1e-6, "Different atlas release")
    require(gap(starts[0], normalized(first)) <= delta + item["start_gap"] / base, "Start gap")
    require(
        gap(ends[-1], normalized(coords("q_stop"))) <= delta + item["end_gap"] / base,
        "Stop gap",
    )
    for left, right in zip(ends, starts[1:]):
        require(gap(left, right) <= 2 * delta + item["joint_position"] / base, "Position jump")
    for j, (node, points) in enumerate(zip(raw["arcs"], ends[::2], strict=True)):
        # The two legs at each Euler node meet in this collinear shape.
        a, b = node[:2]
        axis = [-b, -a, a + b] if j % 2 else [a, b, -a - b]
        for k in range(3):
            actual = abs(points[k] - points[k - 1])
            expected = abs(axis[order[k]] - axis[order[k - 1]]) / base
            require(abs(actual - expected) <= 2 * delta, "Different Euler-node geometry")


def verify(path):
    payload = load(path)
    rows = payload["orbits"]
    require(payload["format"] == 1 and 0 < payload["tolerance"] <= 0.01, "Unsupported encoding")
    with (ROOT / "orbits.csv").open() as f:
        table = list(csv.DictReader(f))
    require(
        len(rows) == len(table) > 0 and set(rows) == {x["id"] for x in table},
        "Incomplete coverage",
    )
    controls = (ROOT / "numerical-checks.jsonl").read_bytes().splitlines()
    inputs = (ROOT / "candidates.jsonl").read_bytes().splitlines()
    for raw, entry, check in zip(inputs, table, controls, strict=True):
        check_record(rows[entry["id"]], raw, entry, json.loads(check), payload["tolerance"])
    print(
        f"Checked {len(rows)} records, {sum(int(q['m']) * 2 for q in table)} flights, both brakes and all joins."
    )
    print("Stored drawing controls only. No trajectory integration performed.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path, nargs="?", default=ROOT.parent / "site/paths.js")
    verify(p.parse_args().input)
