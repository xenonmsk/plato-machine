"""Optional integration of the published shooting witnesses on dyadic grids."""

import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BIN = Path(__file__).resolve().parent / "build"


def integrate(
    program,
    nodes,
    energy,
    order,
    step,
    workers,
    *,
    side_derivatives=False,
    radius=0,
    shrink=0.7,
    minimum=0.018,
    places=10,
):
    """One independent initial value problem per side of each section."""
    binary = BIN / program
    if not binary.is_file():
        raise FileNotFoundError(f"Build the interval kernels first (missing {binary.name})")
    count = 2 * len(nodes)

    def flight(i, factor):
        args = [
            int(side_derivatives),
            order,
            factor,
            radius,
            energy,
            i % 2,
            int(i in (0, count - 1)),
            *nodes[i // 2],
        ]
        proc = subprocess.run(
            [str(binary)],
            input=" ".join(map(str, args)) + "\n",
            capture_output=True,
            text=True,
        )
        if proc.returncode:
            if proc.returncode == 2 and factor >= minimum:
                return flight(i, round(factor * shrink, places))
            raise ValueError(f"{program}, flight {i}, step {factor}: {proc.stderr.strip()}")
        return proc.stdout.split()

    with ThreadPoolExecutor(workers) as pool:
        return list(pool.map(lambda i: flight(i, step), range(count)))


def _interval(energy, workers, nodes, bits, kernel, order, step, radius, derivative):
    shift = bits - (kernel - 27)
    scale = 1 << shift
    if energy * (1 << (bits - 197)) % scale:
        raise ValueError("Energy is off the integration grid")
    pad = (radius + scale - 1) // scale + 1
    rows = integrate(
        f"interval{kernel}",
        [[t >> shift for t in node] for node in nodes],
        (energy * (1 << (bits - 197))) >> shift,
        order,
        step,
        workers,
        side_derivatives=derivative,
        radius=pad,
        shrink=0.78 if bits == 392 else 0.7,
        minimum=0.02 if bits == 392 else 0.018,
    )
    words = []
    result = []
    for row in rows:
        if kernel == 128:
            word = row.pop()
            if len(word) != int(row.pop()) or not word.startswith("0"):
                raise ValueError("Invalid crossing output")
            words.append(word[1:])
        result.append([int(row[0]), *[int(x) << (197 - kernel + 27) for x in row[1:]]])
    return result, words


def enclose_base(bundle, workers):
    root = bundle["base"]
    energy = root["E"]

    box, words = _interval(
        energy, workers, root["X"], 197, 128, 25, 0.106, bundle["radius"], True
    )
    point, _ = _interval(energy, workers, root["X"], 197, 192, 49, 0.122, 0, False)
    return dict(box=box, point=point, crossings=words)


def enclose(bundle, workers):
    packets = enclose_base(bundle, workers)
    energy = bundle["base"]["E"]
    evaluation = bundle["first_evaluation"]
    for level, witness in zip(("fine", "deep", "sharp"), bundle["levels"], strict=True):
        bits = witness["bits"]
        if bits == 392:
            evaluation = [[x << 112 for x in row] for row in evaluation]
            rad = int(bundle["levels"][1]["error"]) << 112
            jac, _ = _interval(energy, workers, evaluation, 392, 192, 53, 0.118, rad, True)
        program, order, step = (
            ("precision6", 84, 0.098)
            if bits == 280
            else ("precision8", 120, 0.098 if bundle["row"] <= 3 else 0.104)
        )
        raw = integrate(
            program,
            evaluation,
            energy << (bits - 197),
            order,
            step,
            workers,
            shrink=0.88,
            minimum=0.055,
            places=9,
        )
        packets[level] = dict(chart=[list(map(int, r)) for r in raw])
        if bits == 392:
            packets[level]["jacobian"] = jac
        evaluation = witness["adjusted"]
    return packets
