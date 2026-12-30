"""Second reconstruction of the census using the stored interval enclosures.

The terminal equations, flight Jacobians and tube bounds are inputs here.
To recompute them use the optional C++17 build as described in README.md.
"""
from pathlib import Path
import argparse
import csv
import subprocess
import sys
from fractions import Fraction as Q
from math import gcd

if not __debug__:
    raise RuntimeError("assertions required")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import boxes
from envelope import D, M, PL, PU, count, eligible
from bands import bands, scale


def solve(cached, rebuild):
    def read(name, job, args):
        file = cached / (name + '.txt')
        if rebuild:
            result = subprocess.run([HERE/'solver/build'/job, *map(str, args)],
                                    capture_output=True, check=True, timeout=180)
            assert not result.stderr
            with file.open('xb') as out:
                out.write(result.stdout)
        return file.read_text(encoding='ascii')

    ratios = boxes.verify(read('family', 'family', [8, 48]))
    print('Uniform row bounds', *[boxes.pair(boxes.Box(t), 7)[1] for t in ratios])
    seen = {}

    def point(p, n):
        if (p, n) not in seen:
            job = (p, n, 80, 112)
            obj = boxes.inspect(read(f'{p}_{n}', 'quarter', job), job)
            boxes.link(p, n, obj)
            t = obj['period']
            k = obj['thickness']
            assert 0 < t.lo <= t.hi < 10000
            assert k.hi <= Q(1, 10**6) or k.lo > Q(1, 10**6)
            seen[p, n] = (t, k, k.hi <= Q(1, 10**6))
        return seen[p, n]

    old = count()
    assert old['sum_lower'] == 31134 and old['sum_upper'] == 31158
    undecided = set(map(tuple, old['undecided']))
    assert len(undecided) == 24
    verdicts = {(p, n): point(p, n)[2] for p, n in sorted(undecided)}
    assert sum(verdicts.values()) == 10

    signed, paired, extra = set(), [], set()
    for p in range(256, 2*10000*M//PL+1):
        for n in range(1, p//256+1):
            if gcd(n, p) != 1:
                continue
            valid = set()
            for j, (certain, possible) in zip([n, -n], eligible(p, n, 10000), strict=True):
                if certain or (possible and verdicts[p, j]):
                    valid.add((p, j))
            signed.update(valid)
            ok, (lo, hi), _ = bands(p, n)
            if ok:
                assert valid == {(p,n), (p,-n)}
                paired.append((Q(lo,scale), Q(hi,scale), p,n))
            else:
                extra.update(valid)

    assert len(paired) == 15548 and len(extra) == 48
    assert len({(p,abs(n)) for p,n in extra}) == 44
    assert len(signed) == 31144 and sum(n > 0 for p,n in signed) == 15552
    groups = paired.copy()
    for p, n in sorted(extra):
        t, k, valid = point(p,n)
        assert valid
        groups.append((2*t.lo*M/PU, 2*t.hi*M/PL, p, n))
    assert len(seen) == 63 and len(groups) == 15596
    expected = {'family.txt'} | {f'{p}_{n}.txt' for p,n in seen}
    assert {p.name for p in cached.glob('*.txt')} == expected
    groups.sort()
    min_gap = min(b[0] - a[1] for a,b in zip(groups, groups[1:]))
    assert min_gap > Q(1, 10**11)
    gap = min(min_gap * Q(PL, 2*M),
              min(Q(PL,M)*4*n**5/(22500*p**4) for _,_,p,n in paired))
    assert gap > Q(3, 10**19)
    print('Shooting classifications:', len(undecided), 'at the boundary,',
          len(extra), 'additional period checks,', len(seen), 'unique files')
    print('Separation in physical time exceeds 3e-19.')
    # Compare only after the separate list is complete.
    with (HERE.parent/'data/periods.csv').open(newline='') as f:
        rows = list(csv.DictReader(f))
    assert signed == {(int(row['p']),int(row['n'])) for row in rows}
    assert len(rows) == len(signed)
    print('Complete signed list agrees with Fourier census.')
    return seen


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--regenerate', type=Path, help='create a new directory using the compiled solvers')
    options = ap.parse_args()
    if options.regenerate:
        options.regenerate.mkdir(parents=True,exist_ok=False)
    solve(options.regenerate or HERE/'endpoints', bool(options.regenerate))
