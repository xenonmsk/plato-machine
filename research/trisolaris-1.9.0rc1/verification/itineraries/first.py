"""A scalene release box with different first middle bodies at two mass boxes."""

import argparse

from word_bounds import CREDIT, HERE, Q, cells, compare, domain, read, require


def check(row, expected):
    spec = row["input"]
    xyz, m = domain(spec)
    half = Q(1, 2**36)
    require(
        spec["bits"] == spec["mass_bits"] == 36
        and Q(spec["x"]) == -Q(1, 256)
        and Q(spec["y"]) == 1,
        "Unexpected position box",
    )
    masses = (1, 1, 1) if expected == 1 else (3, 2, 4)
    require(m == [(v - half, v + half) for v in masses], "Unexpected mass box")
    a, b = xyz["x"]
    c, d = xyz["y"]
    # Opposite squared lengths, labelled 1 and 2, respectively.
    one = ((a - Q(1, 2)) ** 2, (b - Q(1, 2)) ** 2)
    two = ((a + Q(1, 2)) ** 2, (b + Q(1, 2)) ** 2)
    require(
        c > 0
        and b < Q(1, 2)
        and a > -Q(1, 2)
        and min(one) + c * c > max(two) + d * d
        and min(two) + c * c > 1,
        "Side order not strict",
    )
    require(cells.inspect(row) == str(expected), "Unexpected first crossing")
    event = row["events"][0]
    require(cells.interval(event["time"])[1] < 1, "First crossing later than bound")
    return row["word"]


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    p.add_argument("--integrate", action="store_true")
    args = p.parse_args()
    print("Fresh Arb event integration." if args.integrate else "Stored event bounds assumed.")
    for label, name in enumerate(("equal", "unequal"), 1):
        old = read(HERE / (name + "-first.json"))
        check(old, label)
        if args.integrate:
            fresh = cells.compute(old["input"])
            compare(old, fresh)
            check(fresh, label)
        print(
            "Longest edge opposite 1. First middle body",
            label,
            "for masses",
            old["input"]["masses"],
        )


if __name__ == "__main__":
    main()
