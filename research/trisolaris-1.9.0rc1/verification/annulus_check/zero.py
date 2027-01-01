"""Bracket an angular momentum zero by mass variation on the checked branch."""

import json

from cover import SAMPLE, Q, R, audit, need


def bracket():
    v, w, m, _ = R
    low = (1 - v) * (1 - m) ** 2 / (4 * (1 + w))
    high = (1 + v) * (1 + m) ** 2 / (4 * (1 - w))
    a, b, x = Q(7, 16), Q(3, 5), Q(7, 25)
    need(x**3 > Q(1, 48), "slope range")
    need(a**3 / 8 < low**3, "left sign")
    need(high**3 < b**3 / (4 * (2 + b * x)), "right sign")
    # The following numbers use the separate analytic estimates in hierarchy.
    scale = 1 + 2 * b * x**3
    need(Q(126, 100) * a / (2 + b * x) / scale > Q(24, 100), "thickness lower")
    need(Q(264, 100) * b / 2 < Q(80, 100), "thickness upper")
    need(Q(110, 100) ** 2 * scale**3 < Q(115, 100) ** 2, "clock upper")
    return a, b


if __name__ == "__main__":
    audit(json.loads(SAMPLE.read_text()))
    a, b = bracket()
    print(
        f"Stored parameter cover assumed. J crosses zero for m/|r|^(1/3) in ({a}, {b}), -1/48 <= r < 0."
    )
    print("Additional period and thickness constants conditional on hierarchy estimates.")
