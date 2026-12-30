"""All-edge certificates for the no-low case. Python 3.10+, assertions on."""
from itertools import combinations, permutations

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def edge(a, b):
    return (a, b) if a < b else (b, a)


def search(F, T, B, H):
    # B is the blue edge set. H maps each occupied head to its tail.
    # An incompatible red edge between two occupied heads cannot turn blue.
    if any(a in H and b in H and edge(H[a], b) not in F and edge(H[b], a) not in F
           for a, b in F - B):
        return None
    if any(t <= B for t in T):
        return None
    t = next((q for q in T if not q & B), None)
    if t is None:
        return H
    for u, v in sorted(t):
        for x, y in ((u, v), (v, u)):
            if y not in H:
                result = search(F, T, B | {(u, v)}, H | {y: x})
                if result is not None:
                    return result
    return None


def check(F, n):
    T = [set(combinations(q, 2)) for q in combinations(range(n), 3)]
    T = [t for t in T if t <= F]
    H = search(F, T, set(), {})
    assert H is not None, F
    # Check a positive witness directly, independently of the search order.
    B = {edge(x, y) for y, x in H.items()}
    assert B <= F and len(B) == len(H)
    assert all(t & B and t - B for t in T)
    assert all(edge(H[y], z) in F or edge(H[z], y) in F
               for y, z in combinations(H, 2) if edge(y, z) in F - B)


counts = [(1, 1), (2, 2), (4, 8), (10, 63), (29, 958), (120, 27626), (685, 1486597)]
for n, expected in enumerate(counts, 1):
    E = list(combinations(range(n), 2))
    bits = {e: 1 << i for i, e in enumerate(E)}
    fours = [sum(bits[e] for e in combinations(q, 2)) for q in combinations(range(n), 4)]
    maps = [{(i, j): bits[edge(p[i], p[j])] for i, j in E}
            for p in permutations(range(n))]
    seen = bytearray(1 << len(E))
    tested = 0
    for mask in range(len(seen)):
        if seen[mask] or any(mask & t == t for t in fours):
            continue
        F = {e for e in E if mask & bits[e]}
        check(F, n)
        tested += 1
        for p in maps:
            seen[sum(p[e] for e in F)] = 1
    assert (tested, sum(seen)) == expected
    print(n, tested, sum(seen))
