"""Inverse queries for the monotone zero-momentum branch through third mass 1/4."""

import argparse
import json
import math

from verify import B, Q, cases, check_record, cutoff, load, need, powers, solve


def locate(p, n, report):
    need(
        all(type(z) is int for z in (p, n)) and p > 0 and math.gcd(p, n) == 1,
        "coprime pair required",
    )
    if n >= 0:
        return {"decision": "outside retrograde winding convention"}
    d = p - n
    k = -n
    lo, hi = map(Q, report["solutions"]["edge"]["rotation"])
    r = Q(k, d)
    if r > hi:
        return {"decision": "excluded on this branch"}
    if r >= lo:
        return {"decision": "unresolved at the upper mass endpoint"}
    out = {
        "decision": "one third mass on this branch",
        "winding": [p, n, n],
        "relative_turns": d,
        "mass_domain": "0 < m <= 1/4",
        "transverse_syzygies": 2 * d,
    }
    for name in ("first", "near"):
        row = report["solutions"][name]
        if row["winding"] == out["winding"]:
            out["launch"] = row
    return out


def fixed(m, report):
    need(0 < m <= Q(1, 4) and m.denominator <= 10**12, "mass outside supported range")
    for key in ("small", "lower", "fixed", "edge"):
        row = report["solutions"][key]
        if Q(row["mass"][0]) == m == Q(row["mass"][1]):
            return row
    label, wide, domain, _ = next(row for row in cases() if row[2].l <= m <= row[2].r)
    record, z = check_record(
        B(m), [powers(147)] * 3 + [0], (23, 208, 4), wide=wide, speed=(Q(1, 4), 1, 4)
    )
    return {"box": label, "launch": cutoff(z), "receipt": record}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group(required=True)
    group.add_argument("--winding", type=int, nargs=2, metavar=("P", "N"))
    group.add_argument("--mass", type=Q, help="A new mass requires the native worker")
    args = cli.parse_args()
    data = solve(load("receipts.json"))
    need(data == load("results.json"), "table mismatch")
    if args.mass is not None:
        result = fixed(args.mass, data)
    else:
        result = locate(*args.winding, data)
    print(
        json.dumps(
            dict(scope="Stored zero-momentum mass cover assumed", result=result), indent=2
        )
    )


if __name__ == "__main__":
    main()
