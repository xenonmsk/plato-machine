"""Prove local identity of two root receipts on their common mass domain."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

from proof import inspect, mass, require


def compare(left, right):
    """Assume both inclusions have already been checked."""
    require(left["input_sha256"] == right["input_sha256"], "Different input records")
    a, b = left["arithmetic"], right["arithmetic"]

    def intersection(x, y):
        lo = max(Q(x[0]), Q(y[0]))
        hi = min(Q(x[1]), Q(y[1]))
        require(lo <= hi, "Empty parameter or period intersection")
        return [str(lo), str(hi)]

    common = [intersection(u, v) for u, v in zip(a["mass_box"], b["mass_box"], strict=True)]

    def margins(outer, inner, posterior):
        d = []
        for k in ("x", "y", "half"):
            lo, hi = map(Q, outer["root_box"][k])
            u, v = map(Q, inner["root_box"][k])
            if posterior:
                h = Q(inner["posterior_radius"])
                m = (u + v) / 2
                u, v = m - h, m + h
            d.extend([u - lo, hi - v])
        return min(d)

    checks = []
    for label, (x, y) in zip(
        ("second_inside_first", "first_inside_second"), ((a, b), (b, a)), strict=True
    ):
        for posterior in (False, True):
            d = margins(x, y, posterior)
            if d > 0:
                checks.append(
                    dict(
                        direction=label,
                        source="posterior" if posterior else "cube",
                        min_margin=str(d),
                    )
                )
    require(checks, "No strict common-root containment")
    return dict(
        format="trisolaris.return-identity.v1",
        credit=mass.CREDIT,
        source=left["input_sha256"],
        same_local_root=True,
        receipts=[p["record_sha256"] for p in (left, right)],
        common_mass_box=common,
        containment=checks,
        invariant_period=intersection(a["T_star"], b["T_star"]),
        scope="Local identity on the common masses, assuming the stored flow enclosures.",
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("launch", "first", "second"):
        p.add_argument(name, type=Path)
    args = p.parse_args()

    def checked(file):
        return inspect(
            args.launch, json.loads(file.read_bytes(), object_pairs_hook=mass.unique)
        )

    print(json.dumps(compare(checked(args.first), checked(args.second)), indent=2))


if __name__ == "__main__":
    main()
