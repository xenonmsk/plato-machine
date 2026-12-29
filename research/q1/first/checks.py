"""Exact checks for Part I. A full run also repeats the conditional integrations."""
import argparse
import ast
from pathlib import Path
import re
import subprocess
import sys
from fractions import Fraction as Q
from itertools import product
from math import factorial


def require(condition, reason):
    if not condition:
        raise RuntimeError(reason)


def power_sum(r, times, order):
    return sum((-2 * r * t) ** j / factorial(j)
               for t in times for j in range(order + 1))


def pressure():
    lower = Q("0.03680163835")
    upper = Q("0.03680163883")
    early = (Q("9.41733204"), Q("9.41735040"))
    late = (Q("9.41733216"), Q("9.41735052"))
    for r in (lower, upper):
        for t in early + late:
            require(0 < 2 * r * t < 1, "alternating sum domain")
    gap1 = power_sum(lower, late, 19) - 1
    gap2 = 1 - power_sum(upper, early, 20)
    require(gap1 > Q("1e-10"), "lower entropy bound")
    require(gap2 > Q("7e-11"), "upper entropy bound")
    print("rational entropy tests passed, margins > 1e-10 and > 7e-11")


def necklaces():
    # Invert the two divisor sums independently. Compare with a direct
    # search for minimal representatives of primitive reversible cycles.
    x, y = {}, {}
    small = [2, 1, 2, 3, 6, 7, 14, 18, 28, 39, 62, 81]
    for d in range(1, 204):
        earlier = [e for e in range(1, d) if not d % e]
        x[d] = 2 ** (1 + d // 2) - sum(x[e] for e in earlier)
        y[d] = 2 ** ((d + 1) // 2) - sum(y[e] for e in earlier)
        total, remainder = divmod(x[d] + y[d], 2)
        require(not remainder and total >= 1, "positive integer count")
        if d <= len(small):
            require(total == small[d - 1], "printed count")
        if d <= 16:
            found, x_tests, y_tests = 0, 0, 0
            for letters in product("01", repeat=d):
                w = "".join(letters)
                if not all(w < w[j:] + w[:j] for j in range(1, d)):
                    continue
                if w[::-1] not in w + w:
                    continue
                found += 1
                words = [w[j:] + w[:j] for j in range(d)]
                a = sum(z == z[0] + z[:0:-1] for z in words)
                b = sum(z == z[::-1] for z in words)
                require(a + b == 2, "two marked axes")
                x_tests += a
                y_tests += b
            require((found, x_tests, y_tests) == (total, x[d], y[d]), "orbit count")
    require(total == 2 ** 102 - 32782, "count at 1421 syzygies")
    print("axis counts match direct enumeration through d = 16")
    print("C_203 =", total, "= 2^102 - 32782")


def packets():
    blocks = []
    for digits, order in [("3232132", "132"), ("3231231", "231")]:
        tail = "".join(str(1 + order.index(j)) for j in digits)
        blocks.append(tail[::-1] + tail)
    require(blocks == ["32132322323123", "32132122123123"], "label transport")
    for a, b in product(blocks, repeat=2):
        require([j for j in range(27) if (a+b)[j:j+2] == "33"] == [13], "seam")
    print("label transport and all four packet seams passed")


def sharper_constants():
    # Keep the primary flight bounds and the additional integer checks distinct.
    lo, hi = Q("0.03680163841504"), Q("0.03680163875911")
    early = Q("9.417332056223"), Q("9.417350418036")
    late = Q("9.417332143798"), Q("9.417350506549")
    require(0 < 2 * lo * min(early) < 2 * hi * max(late) < 1, "series domain")
    lower = power_sum(lo, late, 19) - 1
    upper = 1 - power_sum(hi, early, 20)
    require(lower > Q("7.6e-14") and upper > Q("4.6e-14"), "sharper pressure bounds")
    require(Q(1014, 1000)**2 > Q(37, 36), "cone normalization")
    scalar = 1 / Q("2.28")
    for d in (Q("2.26"), Q("2.30")):
        require(abs(1/d - scalar) < Q(".004"), "scalar inverse comparison")
    error = Q(".004") * Q("1.014")
    require(scalar - error > Q(".43"), "positive cone coordinate")
    require(scalar/6 + error < Q(".078") < Q(".43")/5, "cone aperture")
    # Independent matrix evaluation at the two monotone inverse corners.
    def form(a, c, b, q):
        x, y = q
        return (b*x*x - 2*c*x*y + a*y*y) / (a*b-c*c)
    minimum = Q(".43") * Q(29, 30) * form(58, -6, 38, (Q(".005"), Q(".025")))
    maximum = Q(37, 36) * form(56, -8, 36, (Q(".007"), Q(".030")))
    require(minimum == Q(160863, 21680000000) > Q(1, 135000), "lower amplification")
    require(maximum == Q(171199, 5856000000), "upper interaction")
    rho = Q(1, 77000)
    require(maximum * (rho + 1/rho) < Q("2.26"), "maximum principle")
    require(110 * 18 * Q(".035") < 14 * 5, "X weight")
    require(110 * 5 * Q(".037") < Q("1.133") * 18, "Y weight")
    require(265 % 7 and min(265, 281) > 7, "comparison with the specified Expo9 code")
    print("rational tests of sharper entropy, cone, decay and weight constants passed")


def replay():
    # These four programs are independent of the primary C++ implementation.
    # Inspect only fresh output. The saved examples are never proof inputs.
    root = Path(__file__).resolve().parent
    if not __debug__:
        raise RuntimeError("enable assertions")
    def fresh(name):
        child = subprocess.run([sys.executable, "-IB", str(root / (name + ".py"))],
                               check=True, text=True, stdout=subprocess.PIPE)
        print(child.stdout, end="", flush=True)
        return child.stdout
    finite = fresh("finite")
    require("17856 tokens" in finite and "All finite checks passed." in finite, "inputs")
    geo = fresh("geometry")
    bands = fresh("clock")
    challenge = fresh("challenge")
    require("Adverse and consistency tests passed." in challenge, "controls")
    require("15744 component tests" in challenge and "48 exact unequal-mass" in challenge,
            "derivative and one-form checks")
    require("5449399 /10^12" in challenge and "4916566 /10^12" in challenge, "correction controls")
    require("All 976 segments passed" in geo, "geometry coverage")
    require("6560 substeps" in bands, "clock coverage")
    counts = 0
    for i in range(8):
        name = f"arc{i:03b}"
        bit = i // 4
        block = re.search(
            name + r" crossings on zero-based segments (.+)\n"
            r"  clearance > (\d+) / 10\^12 slow K < (\d+) / 10000 fast K > (\d+) / 10000\n"
            r"  clock in .+ accepted tubes (\d+) max subdivisions (\d+)", geo)
        require(block, name + " geometry")
        crossings = ast.literal_eval(block.group(1))
        sep, slow, fast, steps, divisions = map(int, block.groups()[1:])
        require(sep >= (55034923, 55096087)[bit], name + " clearance")
        require(slow <= 338 and fast >= (42, 9)[bit], name + " energy")
        require(divisions <= 32, name + " subdivisions")
        counts += steps
        indices = ([15, 25, 58, 72, 82, 91, 102], [14, 25, 58, 72, 81, 90, 102])[bit]
        labels = ("3232132", "3231231")[bit]
        require(crossings == list(zip(indices, map(int, labels))), name + " events")
        timing = re.search(name + r" 820 steps, clock in \((\d+), (\d+)\) /10\^12", bands)
        require(timing, name + " time readback")
        a, b = map(int, timing.groups())
        require((9417332056223, 9417350418036)[bit] <= a < b <=
                (9417332143798, 9417350506549)[bit], name + " time")
    require(counts == 2164, "geometry substeps")
    print("all additional checks passed for the eight matched flight boxes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="repeat conditional geometry and time tests")
    options = parser.parse_args()
    pressure()
    packets()
    necklaces()
    sharper_constants()
    if options.full:
        replay()
