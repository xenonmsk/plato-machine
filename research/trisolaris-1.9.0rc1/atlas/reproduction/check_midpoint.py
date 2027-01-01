"""Two analytic controls and a rejection test for the compiled Cartesian checker."""

import argparse
import ctypes as C
from math import cos, pi, sin, sqrt
from pathlib import Path

from cartesian import bind, require


def flight(kernel, y, t, e):
    data = (C.c_double * 28)(*(u for v in [*y, t, e] for u in (v, 0.0)))
    answer = (C.c_double * 18)()
    word = C.create_string_buffer(256)
    result = kernel(data, 0.17, 2e-22, answer, word)
    return result, answer


def run(kernel):
    # Collinear free fall from rest, stopping strictly before collision.
    phi = pi / 6
    t = (phi + sin(phi) * cos(phi)) / sqrt(2.5)
    start = [-1, 0, 1, 0, 0, 0] + [0.0] * 6
    status, raw = flight(kernel, start, t, -2.5)
    require(status == 0, "collinear control failed")
    r = cos(phi) ** 2
    speed = sqrt(2.5) * sin(phi) / cos(phi)
    target = [-r, 0, r, 0, 0, 0, speed, 0, -speed, 0, 0, 0]
    error = max(abs(x - y) for x, y in zip(raw[:12], target, strict=True))
    require(error < 2e-13, "wrong radial return")
    print("radial", error)
    # A uniformly rotating equilateral triangle of circumradius one.
    omega = 3.0 ** (-0.25)
    points = [(cos(i * 2 * pi / 3), sin(i * 2 * pi / 3)) for i in range(3)]
    initial = [u for p in points for u in p] + [
        u for x, y in points for u in (-omega * y, omega * x)
    ]
    status, raw = flight(kernel, initial, 2 * pi / omega, -sqrt(3.0) / 2)
    require(status == 0, "equilateral control failed")
    error = max(abs(x - y) for x, y in zip(raw[:12], initial, strict=True))
    require(error < 2e-12, "wrong equilateral return")
    print("equilateral", error)
    status, _ = flight(kernel, [0.0] * 12, 1, -1.0)
    require(status != 0, "collision must be rejected")
    print("collision rejected")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kernel", type=Path)
    run(bind(parser.parse_args().kernel))
