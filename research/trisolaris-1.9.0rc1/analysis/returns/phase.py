"""Check the opposite brake of the same motion on the reflected section."""

from copy import deepcopy
from fractions import Fraction as Q

from verify import CASES, DATA, assess, events, read, require, source_check


def reverse(report):
    n = len(report["marks"]) - 1
    require(
        n * 2 == report["least_marked_period"] and report["chi"] == 1,
        "even discrete cycle required",
    )
    r = deepcopy(report)
    r["marks"] = []
    for j, item in enumerate(reversed(report["marks"])):
        q = deepcopy(item)
        q.update(mark=j, orientation=(-1) ** j)
        for k in ("time", "normalized_time"):
            a, b = report["marks"][-1][k]
            c, d = q[k]
            q[k] = [a - d, b - c] if j else [0, 0]
        q["chart"][2:] = [[-b, -a] for a, b in q["chart"][2:]]
        r["marks"].append(q)
    r["half_blocks"] = [block[::-1] for block in reversed(report["half_blocks"])]
    r["word"] = (
        report["word"][len(report["word"]) // 2 :] + report["word"][: len(report["word"]) // 2]
    )
    # This derived record is for the marker projection only.
    for key in ("syzygies", "dilation_zeros", "source_sha256"):
        r.pop(key, None)
    return r


def brakes(report, plan):
    p = read(events.PARENT)["arithmetic"]["root_box"]
    output = []
    for row in (report["marks"][0], report["marks"][-1]):
        xy = dict(
            zip(
                ("x", "y"),
                [[str(Q(x, report["scale"])) for x in col] for col in row["chart"][:2]],
                strict=True,
            )
        )
        modes = assess.normalized_modes(xy, p, plan)
        output.append([(s.lo, s.hi) for s in modes])
    return output


def phase_test(report, plan):
    alt = reverse(report)
    positions = brakes(report, plan)
    require(positions == brakes(alt, plan)[::-1], "stop exchange")
    turns = events.winding(report)
    repeat = events.winding(alt)
    require(turns["winding"] == repeat["winding"], "discrete lift changed")
    for a, b in zip(turns["modes"], repeat["modes"], strict=True):
        rows = a["deviation_from_parent"]
        n = len(rows) // 2
        for x, y in zip(rows[n:] + rows[:n], b["deviation_from_parent"], strict=True):
            require(max(x[0], y[0]) <= min(x[1], y[1]), "different lifted step")
    half = "".join(alt["half_blocks"])
    require(alt["word"] == half + half[::-1], "reversed word")
    return turns["winding"], positions


if __name__ == "__main__":
    plan = source_check()
    flips = []
    for k in CASES:
        data = read(DATA / k / "proof.json")
        from verify import proof

        proof.inspect(DATA / k / "launch.json", data)
        t = events.check(data["event_log"], data)
        w, pos = phase_test(t, plan)
        labels = [assess.cone([assess.Box(lo, hi) for lo, hi in pairs]) for pairs in pos]
        print(k, w, *labels)
        if len(set(labels)) > 1:
            flips.append(k)
    require(
        set(flips) == {"14-positive-0", "probe-223", "22-counter", "26-positive-307"},
        "unexpected phase changes",
    )
