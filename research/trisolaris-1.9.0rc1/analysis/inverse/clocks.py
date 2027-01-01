"""Compare clocks at common energy, at common |J| and between the two scales."""

import csv
import io
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, localcontext

from catalogue import HERE, I, catalogue, invariants, require
from search import cube_root


def log_at(q):
    """Enclose log(q) by the positive atanh series with a geometric tail."""
    require(1 < q <= 2, "logarithm outside the comparison range")
    a = (q - 1) / (q + 1)
    value = 2 * sum(a**j / j for j in range(1, 32, 2))
    return I(value, value + 2 * a**33 / (33 * (1 - a * a)))


def positive_log(box):
    return I(log_at(box.lo).lo, log_at(box.hi).hi)


def outward(x, up):
    with localcontext() as ctx:
        ctx.prec = 14
        ctx.rounding = ROUND_CEILING if up else ROUND_FLOOR
        return str(Decimal(x.numerator) / Decimal(x.denominator))


def periods(a, b):
    require(a.momentum.lo > 0 > b.momentum.hi, "momentum signs")
    ta, tb = a.period, b.period
    ja, jb = a.momentum, -b.momentum
    require(ja.lo > jb.hi and ta.lo > 0 and tb.lo > 0, "unresolved separation")
    # No dependence on rounding or on an interval being a singleton.
    energy = tb - ta
    momentum = tb / (jb.square() * jb) - ta / (ja.square() * ja)
    require(not energy.contains(0) and momentum.lo > 0, "unresolved clock difference")
    require((a.thickness - b.thickness).lo > 0, "thickness ordering")
    # Check the fixed-|J| sign again directly from all physical state boxes.
    spin = [invariants(r.masses, r.q, r.v)[1] for r in (a, b)]
    require(spin[0].lo > -spin[1].lo > 0 and spin[1].hi < 0, "unresolved inertial magnitude")
    require(tb.lo * spin[0].lo ** 3 > ta.hi * (-spin[1].lo) ** 3, "inertial comparison")
    crossing = None
    if energy.hi < 0:
        crossing = positive_log(ta / tb) / (positive_log(ja / jb) * 3)
        require(0 < crossing.lo <= crossing.hi < 1, "unresolved interpolation crossing")
    # At this energy ratio E_minus/E_plus both physical periods agree.
    ratio = cube_root(tb / ta).square() - 1
    require(not ratio.contains(0) and (ratio * energy).lo > 0, "unresolved energy mismatch")
    return energy, momentum, ratio, crossing


def compare(rows):
    result = []
    pairs = {}
    for row in rows:
        if row.family not in ("equal", "asym"):
            continue
        p, n, _ = row.winding
        key = tuple(m.lo for m in row.masses) + (p, abs(n))
        require(all(m.lo == m.hi for m in row.masses), "fixed masses required")
        pair = pairs.setdefault(key, {})
        require((n > 0) not in pair, "repeated orientation")
        pair[n > 0] = row
    for key, pair in sorted(pairs.items()):
        require(len(pair) == 2, "missing orientation")
        a, b = pair[True], pair[False]
        record = dict(positive=a.name, negative=b.name, p=key[3], n=key[4])
        for name, value in zip(
            ("gap_energy", "gap_momentum", "energy_ratio_offset", "lambda"),
            periods(a, b),
            strict=True,
        ):
            for edge, up in (("lo", False), ("hi", True)):
                record[f"{name}_{edge}"] = (
                    "" if value is None else outward(value.hi if up else value.lo, up)
                )
        result.append(record)
    require(len(result) == 37, "incomplete comparisons")
    return result


def csv_text(rows):
    out = io.StringIO()
    w = csv.DictWriter(out, fieldnames=rows[0].keys(), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return out.getvalue()


def replay():
    rows = compare(catalogue())
    require(csv_text(rows) == (HERE / "clocks.csv").read_text(), "changed scale comparison")
    print("Checked 37 orientation pairs using stored enclosures.")
    print("T_minus > T_plus at common |J| in all 37.")
    print("Ordering changed by scale in", sum(bool(r["lambda_lo"]) for r in rows), "pairs.")


if __name__ == "__main__":
    replay()
