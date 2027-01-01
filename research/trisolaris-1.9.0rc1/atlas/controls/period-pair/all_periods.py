"""Check all period comparisons with the two refined pairs. Stored bounds only."""

import gzip
import json
from itertools import combinations

from check import HERE, PAIRS, ROOT, check, ensure, exact, parse, read_case


def verify():
    sources = ROOT / "atlas" / "proofs"
    periods = {}
    for path in sorted(sources.glob("*.json.gz")):
        z = parse(gzip.decompress(path.read_bytes()))
        key = z["id"]
        ensure(key + ".json.gz" == path.name and key not in periods, "Unexpected witness path")
        a, b = map(exact, z["witness"]["T_star"])
        ensure(0 < a <= b, "Invalid period")
        periods[key] = a, b
    ensure(len(periods) == 100, "Missing records")
    for parent in PAIRS:
        result = check(parent=parent)
        target = "difference.json" if parent == 28 else "difference-656.json"
        ensure(result == parse((HERE / target).read_bytes()), "Stored difference changed")
        for name in PAIRS[parent]:
            a, b, _ = read_case(name, False, False, 1)
            periods[name] = a, b
    ensure(check(second=True) == parse((HERE / "repeat.json").read_bytes()), "Repeat mismatch")
    gaps = []
    for (i, (a, b)), (j, (x, y)) in combinations(periods.items(), 2):
        separation = max(a - y, x - b)
        ensure(separation > 0, "Unresolved comparison " + i + " and " + j)
        gaps.append((separation, i, j))
    gap, i, j = min(gaps)
    return dict(
        records=len(periods),
        comparisons=len(gaps),
        closest=[i, j],
        minimum_gap_rational=str(gap),
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
