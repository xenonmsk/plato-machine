"""Relate a local interval zero to both labelled brakes of a submitted candidate."""

from dataclasses import dataclass
from math import isqrt

from geometry import S, ceiling, require
from shooting import scaled


@dataclass(frozen=True)
class Disk:
    """Complex disk in grid units. The centre is (x + i y)/S."""

    x: int
    y: int
    r: int = 0

    def norm(self):
        return isqrt(self.x**2 + self.y**2)

    def upper(self):
        return self.norm() + 1 + self.r

    def __neg__(self):
        return Disk(-self.x, -self.y, self.r)

    def __add__(self, other):
        return Disk(self.x + other.x, self.y + other.y, self.r + other.r)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        # The two floors displace the complex centre by less than two grid units.
        error = self.r * other.upper() + other.r * (self.norm() + 1)
        return Disk(
            (self.x * other.x - self.y * other.y) // S,
            (self.y * other.x + self.x * other.y) // S,
            2 + ceiling(error, S),
        )

    def __truediv__(self, other):
        low = other.norm() - other.r
        require(low > 0, "Ambiguous frame rotation")
        d = other.x**2 + other.y**2
        x = S * (self.x * other.x + self.y * other.y) // d
        y = S * (self.y * other.x - self.x * other.y) // d
        error = S * self.r + (isqrt(x * x + y * y) + 3) * other.r
        return Disk(x, y, 2 + ceiling(error, low))


def positions(row):
    x, rx, y, ry, u, ru, v, rv = row[2:10]
    a = Disk(x, y, rx + ry)
    b = Disk(u, v, ru + rv)
    return a, b, -(a + b)


def edge(row):
    a, b, _ = positions(row)
    return b - a


def sides(q):
    lengths = [q[j] - q[j - 1] for j in range(3)]
    low = sorted(t.norm() - t.r for t in lengths)
    high = sorted(t.upper() for t in lengths)
    require(low[0] > 0, "Indeterminate brake triangle")
    return [[a * S // high[-1], ceiling(b * S, low[-1])] for a, b in zip(low[:2], high[:2])]


def distance(q, submitted):
    return max(
        (a - Disk(int(scaled(x)), int(scaled(y)), 2)).upper()
        for a, (x, y) in zip(q, submitted, strict=True)
    )


def bind(record, root, box, radius):
    """All inequalities, including the comparison to printed input, use integers."""
    nodes = root["X"]
    energy = -root["E"]
    require(
        energy > 0 and abs(energy + scaled(record["energy"])) * 10**14 <= S, "Energy mismatch"
    )
    displacement = max(
        abs(x - scaled(y)) + radius
        for a, b in zip(nodes, record["arcs"], strict=True)
        for x, y in zip(a, b, strict=True)
    )
    require(displacement * 10**6 < S, "Root too far from submitted nodes")
    t = 2 * sum(row[4] + row[5] for row in nodes)
    error = 4 * len(nodes) * radius
    low, high = t - error, t + error
    require(low > 0 and (abs(t - scaled(record["T"])) + error) * 10**7 < low, "Period mismatch")
    invariant = [isqrt(a * a * energy**3 // S**3) + i for i, a in enumerate((low, high))]
    if "Ts" in record:
        require(
            max(abs(x - scaled(record["Ts"])) for x in invariant) * 10**7 < invariant[0],
            "Scale-invariant period mismatch",
        )

    # At a true joint the two edge lengths agree. Their ratio maps the next
    # chart back to the preceding one, including its accumulated orientation.
    first = positions(box[0])
    last = positions(box[-1])
    rotation = Disk(S, 0)
    for i in range(1, len(box) - 1, 2):
        rotation = rotation * (edge(box[i]) / edge(box[i + 1]))
    if len(nodes) % 2:
        last = [-last[1], -last[0], -last[2]]
    last = [rotation * z for z in last]
    offsets = [distance(first, record["q0"]), distance(last, record["q_stop"])]
    require(max(offsets) * 10**7 < S, "Labelled brake mismatch")
    clearance = isqrt(min(row[1] for row in box) * S)
    require(clearance > 0, "Collision exclusion failed")
    return dict(
        denominator=S,
        T=[low, high],
        T_star=invariant,
        normalized_sides=[sides(first), sides(last)],
        labelled_brakes=[[[a.x, a.y, a.r] for a in q] for q in (first, last)],
        brake_distance_upper=offsets,
        node_distance_upper=ceiling(displacement.numerator, displacement.denominator),
        clearance_lower=clearance,
    )
