"""Compare with the first proof only after the independent arithmetic replay."""

import sys

from verify import SOURCE, I, Q, evaluate, load, need

sys.path.insert(0, str(SOURCE))
import audit  # noqa: E402


def main():
    current = evaluate(load("records.json"))
    records = load("../zero_periodic/receipts.json")
    original = audit.study(records)
    need(original == load("../zero_periodic/results.json"), "previous report changed")
    for i, row in enumerate(current["pairs"]):
        for j, side in enumerate(("left", "right")):
            profile = [156, 0] if i == 2 else [60, 82]
            record = records[2 + 2 * i + j]["receipt"]
            p, _, _, _ = audit.parse(record, profile, 3)
            for name, limits in zip(("x", "y", "t"), row[side]["root"], strict=True):
                need(
                    (I(*limits) - p[name].lo).mag() < Q(2) ** -profile[0],
                    "outside first root box",
                )
            need(
                I(*row[side]["period"]).overlaps(I(*original["examples"][i][side]["period"])),
                "period",
            )
            for u, v in zip(
                row[side]["indices"], original["examples"][i][side]["indices"], strict=True
            ):
                need(I(*u).overlaps(I(*v)), "spectrum")
    # Bound the complete critical point using the near fixed-x displacements.
    old_center = [Q(x) for x in original["graph_center"]]
    for k, (a, b) in enumerate(zip(old_center, map(Q, current["center"]), strict=True)):
        width = Q(2) ** (-47 if k == 0 else -45)
        need(abs(a - b) + Q(1, 10**18) < width, "different critical box")
    for k, field in ((0, "critical_x"), (2, "critical_mass")):
        need(I(*current[field]).overlaps(I(*original["critical_box"][k])), "critical location")
    print("Six common root inclusions. The critical point lies in the first graph box.")


if __name__ == "__main__":
    main()
