"""Outward-rounded free-fall coordinates and comparisons on the catalogue grid."""

import csv
from decimal import Decimal
from fractions import Fraction
from math import isqrt

from binding import Disk
from catalogue import FIELDS, H, ceil_div, gap, require, rounding


def _cell(pair):
    """Only publish decimal places shared by both closed endpoints."""
    lo, hi = pair
    require(0 <= lo <= hi, "Invalid scalar enclosure")
    try:
        text, places, digits = rounding(pair)
        if digits <= 0:
            digits = None
    except ValueError:
        # An isosceles brake may have x=0. A box may also straddle a power
        # of ten, in which case no common count of significant digits is given.
        text = places = digits = None
        for n in range(1 - len(str(hi // H)), 119):
            factor = 2 * 10 ** max(0, n)
            scale = H * 10 ** max(0, -n)
            q = (factor * lo + scale) // (2 * scale)
            if q != (factor * hi + scale) // (2 * scale):
                break
            if n < 0:
                continue
            whole, fraction = divmod(q, 10**n)
            text = f"{whole}.{fraction:0{n}d}" if n else str(whole)
            places = n
    return dict(
        lo_num=str(lo),
        hi_num=str(hi),
        rounded=text,
        decimal_places=places,
        significant_digits=digits,
    )


def _orientation(q, lengths):
    # The body opposite the shortest side is the left end of the unit base.
    order = sorted(range(3), key=lambda j: lengths[j][0])
    i, j, k = order
    if lengths[i][1] >= lengths[j][0] or lengths[j][1] >= lengths[k][0]:
        return None, None
    base = q[j] - q[i]
    area = Disk(base.x, -base.y, base.r) * (q[k] - q[i])
    return [n + 1 for n in order], area.y < 0 if abs(area.y) > area.r else None


def normalize(q, period, label):
    """Input disks use 197 fractional bits, the invariant period uses 392."""
    edges = [q[j - 1] - q[j - 2] for j in range(3)]
    lengths = [(z.norm() - z.r, z.upper()) for z in edges]
    order, reflect = _orientation(q, lengths)
    # Sorting lower and upper endpoints separately encloses the order
    # statistics even if the ordering of the labels is unresolved.
    low, high = (sorted(t[j] for t in lengths) for j in (0, 1))
    require(low[0] > 0, "Unresolved separation at a brake")
    sides = [
        (left * H // high[2], min(H, ceil_div(right * H, low[2])))
        for left, right in zip(low[:2], high[:2])
    ]
    (a, A), (b, B) = sides
    require(a > 0 and A + B >= H, "Inconsistent triangle bounds")
    x = max(0, (b * b - A * A) // (2 * H)), min(H // 2, ceil_div(B * B - a * a, 2 * H))
    y = isqrt(max(0, a * a - (H // 2 - x[0]) ** 2)), isqrt(A * A - (H // 2 - x[1]) ** 2) + 1

    # E_free has magnitude 1 + 1/a + 1/b in the unit-base normalization.
    e = H + H * H // A + H * H // B
    E = H + ceil_div(H * H, a) + ceil_div(H * H, b)
    free = (
        period[0] * H * H // (isqrt(E**3 * H) + 1),
        ceil_div(period[1] * H * H, isqrt(e**3 * H)),
    )
    return dict(
        phase=label,
        body_order=order,
        reflect_y=reflect,
        sides_num=[list(map(str, t)) for t in sides],
        x=_cell(x),
        y=_cell(y),
        T_free=_cell(free),
        T_star=_cell(period),
    )


def csv_row(orbit, phase):
    order = phase["body_order"]
    reflect = phase["reflect_y"]
    row = [
        orbit["row"],
        orbit["id"],
        phase["phase"],
        orbit["symmetry"],
        "-".join(map(str, order)) if order else None,
        None if reflect is None else int(reflect),
    ]
    for field in ("rounded", "decimal_places", "significant_digits"):
        row.extend(phase[k][field] for k in FIELDS)
    return row


def limits(phase, key):
    return int(phase[key]["lo_num"]), int(phase[key]["hi_num"])


def shape_gap(first, second):
    """Lower bound for the maximum norm difference of (a,b,x,y)."""

    def coordinates(phase):
        sides = [tuple(map(int, pair)) for pair in phase["sides_num"]]
        return [*sides, limits(phase, "x"), limits(phase, "y")]

    return max(
        0, *(gap(a, b) for a, b in zip(coordinates(first), coordinates(second), strict=True))
    )


def compare(first, second):
    a, b = first["phases"], second["phases"]
    dt = max(0, gap(limits(a[0], "T_star"), limits(b[0], "T_star")))
    # An equivalence maps the two stops to each other in one of two orders.
    dq = min(
        max(shape_gap(x, y) for x, y in zip(a, order, strict=True)) for order in (b, b[::-1])
    )
    return dict(
        first=first["id"],
        second=second["id"],
        result="distinct" if dt or dq else "unresolved",
        T_star_gap_lower_num=str(dt),
        shape_gap_lower_num=str(dq),
    )


def _column(text):
    value = Decimal(text)
    require(
        value.is_finite()
        and abs(value.as_tuple().exponent) <= 400
        and abs(value.adjusted()) <= 400,
        "Unsupported printed decimal",
    )
    z = Fraction(value)
    unit = Fraction(10) ** value.as_tuple().exponent

    def box(radius):
        low, high = (z - radius) * H, (z + radius) * H
        return low.numerator // low.denominator, ceil_div(high.numerator, high.denominator)

    return z, box(0), box(unit / 2)


def printed_rows(source, is_csv):
    """Read free-fall starts, keeping the resolution of trailing decimal zeros."""
    if is_csv:
        reader = csv.DictReader(source, strict=True)
        keys = reader.fieldnames or []
        require({"x", "y"} <= set(keys) and len(set(keys)) == len(keys), "Need CSV columns x,y")
    else:
        keys = ["x", "y", "T_free", "T_star"]
        reader = (
            dict(zip(keys, row.split(), strict=True))
            for row in source
            if row.strip() and not row.lstrip().startswith("#")
        )
    rows = []
    for index, row in enumerate(reader, 1):
        require(None not in row, f"Extra fields in reference row {index}")
        columns = {k: _column(row[k]) for k in FIELDS if k in keys}
        x, y = columns["x"][0], columns["y"][0]
        require(
            0 <= x <= Fraction(1, 2) and y >= 0 and (x + Fraction(1, 2)) ** 2 + y * y <= 1,
            f"Expected a normalized free-fall triangle at reference row {index}",
        )
        require(x != Fraction(1, 2) or y != 0, "Collision in reference table")
        for k in ("T_free", "T_star"):
            if k in columns:
                require(columns[k][0] > 0, "Nonpositive reference period")
        rows.append(columns)
    require(rows, "Empty comparison table")
    return rows


def printed_comparison(orbit, phase, rows):
    """Distances from the enclosure to printed coordinates and half-unit boxes."""
    x, y, t = (limits(phase, k) for k in ("x", "y", "T_star"))
    nearest, rounded, periods = None, None, None
    possible = []
    for i, row in enumerate(rows, 1):

        def difference(j):
            return max(0, gap(x, row["x"][j]), gap(y, row["y"][j]))

        distance, sensitivity = difference(1), difference(2)
        if nearest is None or distance < nearest[0]:
            nearest = distance, i
        rounded = sensitivity if rounded is None else min(rounded, sensitivity)
        if not sensitivity:
            possible.append(i)
        if "T_star" in row:
            dt = max(0, gap(t, row["T_star"][1]))
            periods = dt if periods is None else min(periods, dt)
    return dict(
        id=orbit["id"],
        phase=phase["phase"],
        xy_gap_lower_num=str(nearest[0]),
        minimizing_row=nearest[1],
        xy_half_unit_gap_lower_num=str(rounded),
        xy_half_unit_overlaps=possible,
        T_star_gap_lower_num=str(periods) if periods is not None else None,
    )
