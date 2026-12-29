"""Independent finite checks for the exchange proof. Python 3.11+, no packages."""
from itertools import combinations, product


def powerset(items):
    items = list(items)
    for size in range(len(items)+1):
        for s in combinations(items, size):
            yield frozenset(s)


def trace_check():
    patterns = 0
    for c in (2, 3, 4):
        vertices = set(range(c))
        for edges in powerset(combinations(vertices, 2)):
            cliques = [s for s in powerset(vertices) if len(s) >= 2
                       and all(tuple(sorted(e)) in edges for e in combinations(s, 2))]
            maximal = [s for s in cliques if not any(s < t for t in cliques)]
            for traces in powerset(maximal):
                if not traces:
                    continue
                patterns += 1
                common = set.intersection(*(set(t) for t in traces))
                arrows = {(x, z) for x in common for t in traces for z in t if z != x}
                if c <= 3:
                    assert len(arrows) >= 2
                    assert c != 2 or len(common) == 2
                for unmarked in powerset(vertices):
                    if len(unmarked) >= 2:
                        continue
                    marked = vertices - unmarked
                    if any(all(t & h for t in traces) for h in powerset(marked) if len(h) <= 2):
                        continue
                    assert len(unmarked) == 1 and c in (3, 4)
                    if c == 4:
                        assert common == unmarked and len(arrows) == 3
                        assert len(traces) == 3 and all(len(t) == 2 for t in traces)
    return patterns


def feasible(a, u, n=67, delta=0):
    d = 13-a
    # Enumerate integer relaxations at n=67, the weakest admissible order.
    for s in range(a, min(13, u)+1):
        D, b = u-s, s-a
        if s == 12 and 3*u > 206-n:
            continue
        for t in range(d*b-4*D+1):
            if t <= 1 and D > b+1:
                continue
            if s == 13:
                budget = 2*(117-n-u)-delta-t
                if budget < 0 or 2*D > d*min(b, budget)+2*t:
                    continue
            yield s, t


def check():
    print("Local trace systems:", trace_check())
    caps = []
    for a in range(14):
        # u <= 13 + floor(13**2/4) = 55 from the first inequality.
        caps.append(max(u for u in range(a, 56) if list(feasible(a, u))))
    print("Upper bounds from integer relaxation:", caps)
    assert caps[:8] == [46, 46, 42, 37, 32, 28, 24, 21] and max(caps[8:]) <= 19
    splits = [(a, b, caps[a], caps[b]) for a, b in product(range(14), repeat=2)
              if a <= b and a+b >= 8 and caps[a]+caps[b] >= 67]
    assert splits == [(1, 7, 46, 21)]
    assert {s for s, t in feasible(1, 46)} == {13}
    assert list(feasible(1, 46, delta=0)) == [(13, 2), (13, 3)]
    assert not list(feasible(1, 46, delta=1))
    assert not list(feasible(1, 46, delta=2))
    assert any(caps[a]+caps[7-a] >= 67 for a in range(8))
    assert caps[2]+caps[6] == 66
    print("Only candidate:", splits[0], "with pure vertex degree exactly 13.")
    print("Final contradiction is analytic. No unrestricted conclusion.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check()
