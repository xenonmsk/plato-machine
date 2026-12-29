"""Finite angle exclusion for BrakeAtlas. Run public_jet.py to check inputs."""
from fractions import Fraction as Q
from math import ceil, floor, gcd
import sys

if not __debug__ or not sys.flags.isolated:
    raise SystemExit("Use python3 -IB public_jet.py with the data path.")


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def neg(x):
    return -x[1], -x[0]


def sub(x, y):
    return add(x, neg(y))


def scale(s, x):
    return min(s*x[0],s*x[1]), max(s*x[0],s*x[1])


def inside(x, y):
    return y[0] < x[0] <= x[1] < y[1]


# Machin's identity. Two consecutive partial sums bracket arctan(1/q).
def atan(q, n):
    t = sum(Q((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(n))
    w = t + Q((-1)**n, (2*n+1)*q**(2*n+1))
    return min(t, w), max(t, w)


PI = sub(scale(16, atan(5, 80)), scale(4, atan(239, 28)))
assert 3 < PI[0] < PI[1] < 4 and PI[1]-PI[0] < Q(1, 10**105)


def index_at_turn(x):
    """Enclose 2 cos(2 pi x) by Taylor through degree 121 with integer rounding."""
    assert Q(0) < x < Q(1, 2)
    lo, hi = scale(2*x, PI)
    grid = 10**95
    lo2, hi2 = floor(lo**2*grid), ceil(hi**2*grid)
    a = b = grid
    lower = upper = 0
    for j in range(61):
        if j % 2:
            lower -= b
            upper -= a
        else:
            lower += a
            upper += b
        den = grid*(2*j+1)*(2*j+2)
        a = (a*lo2)//den
        b = -((-b*hi2)//den)
    # b bounds the absolute first omitted term. Taylor's inequality applies.
    return Q(2*(lower-b), grid), Q(2*(upper+b), grid)


def turn_bounds(z, digits, lows):
    """Certify tight inner and outer bounds for the whole interval of turns."""
    L, H = lows
    l, l1, h, h1 = [Q(t, 10**digits) for t in (L, L+1, H, H+1)]
    assert 0 < l < l1 < h < h1 < Q(1, 2)
    for x, y, endpoint in ((l, l1, z[1]), (h, h1, z[0])):
        assert index_at_turn(x)[0] > endpoint > index_at_turn(y)[1]
    return (l, h1), (l1, h)


def crossings(outer, inner, upto):
    """All primitive or imprimitive possible plane resonances through the cap."""
    d = 1
    for interval in outer:
        for t in interval:
            d = d*t.denominator//gcd(d,t.denominator)
    (l1,h1),(l2,h2) = [[int(d*t) for t in interval] for interval in outer]
    hits = []
    for a in range(upto+1):
        for b in range(-(upto-a), upto-a+1):
            if a == 0 and b <= 0:
                continue
            L = l1*a+min(l2*b,h2*b)
            H = h1*a+max(l2*b,h2*b)
            for c in range(-((-L)//d), H//d+1):
                assert inside((c, c), add(scale(a, inner[0]), scale(b, inner[1])))
                hits.append((a+b if b >= 0 else a-b, a, b, c))
    return sorted(hits)


# Outward projection from public_jet.py. Its independent event correction
# starts from the external 400-bit frame and terminal Taylor enclosures.
PUBLIC_Z = (
    (-1465232950535408638850189599004700756927654909300816133642206287288161622430844198588375823,
     -1465232950535408638850189599004700756927654909300816133642206287288161614762616036728813832),
    (802108075733230368968046277991830782813729570182683974835800920152804639131731734154286370,
     802108075733230368968046277991830782813729570182683974835800920152804671623078629100108401))
PUBLIC_T = ((13856,13857),(1623,1624),(1623,1624),(4792,4793))


def angular_test():
    z = [tuple(Q(t,10**90) for t in pair) for pair in PUBLIC_Z]
    bounds = [
        turn_bounds(z[0],82,(3808505367748615859287106058282100604514861537041453025983997284510954055427373847,
                             3808505367748615859287106058282100604514861537041453025983997284510954064392710880)),
        turn_bounds(z[1],82,(1843219777060908834202684808368147954549694199463951512591738212812725744055255775,
                             1843219777060908834202684808368147954549694199463951512591738212812725772280427127))]
    outer,inner=zip(*bounds)
    assert crossings(outer,inner,509) == []
    print("No mixed or single-mode resonance through order 509.")
    broad = [
        turn_bounds((Q('-1.4654'),Q('-1.4652')),14,(38084668440113,38087006871425)),
        turn_bounds((Q('0.8020'),Q('0.8022')),14,(18431399217478,18433136610328))]
    outer, inner = zip(*broad)
    assert crossings(outer,inner,45) == [(25, 17, -8, 5)]
    print("Control. The broad cosine box cannot exclude (17,-8,5).")
