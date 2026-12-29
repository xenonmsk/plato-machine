"""Finite numerical controls for selected inequalities in the supplement."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import floor, log

if __name__ != "__main__" or not __debug__:
    raise SystemExit("Usage: python3 -IB checks.py")


def scales():
    lam = Q(1, 135000)
    delta = Q(2924, 10**8)/Q(226, 100)
    assert delta**2 < lam < delta < Q(1, 77000)
    vmin = Q(43, 100)*Q(23, 24)*(38*5**2 + 12*5*25 + 58*25**2)/(2168*1000**2)
    assert vmin > Q(7, 10**6)
    assert Q(2, 5)*Q(140, 10**12)**2*135000**4 > 2
    bounds = (1/Q('2.26') - 1/Q('2.28'), 1/Q('2.28') - 1/Q('2.30'))
    assert max(bounds) < Q('.004')
    assert Q(1, 4)*Q(43, 100) > Q(1, 5)/Q('2.28') + Q('.004')*Q('1.02')
    assert 1/Q('2.28') - Q('.004')*Q('1.02') > Q(43, 100)
    print('Cone and depth estimates passed')
    print('Pressure bounds', log(2)/log(1/lam), log(2)/log(1/delta))


def bits(n):
    return [''.join(x) for x in product('01', repeat=n)]


def counts(w,n):
    return Counter(w[i:i+n] for i in range(len(w)-n+1))


def suffix(x,y):
    return next(i for i, (u, v) in enumerate(zip(x[::-1], y[::-1])) if u != v)


def discrete():
    a, b, c = '01000', '00100', '00010'
    assert a[::-1] < b[::-1] < c[::-1]
    assert [suffix(a,b), suffix(b,c), suffix(a,c)] == [2,1,1]
    total = 0
    for N in range(8, 14):
        for u in bits(N-5):
            if not u.endswith('0'):
                continue
            for v in (a,b,c):
                w = u + v[::-1]
                for i,j in ((0,0),(1,0),(1,1)):
                    if i==j and int(w[0]) != i:
                        continue
                    W = w + w[i:N-j][::-1]
                    d,k = len(W), W.count('1')
                    assert d == 2*N-i-j
                    assert k == 2*(u.count('1')+1) - i*int(w[0])
                    assert all(W[t] == W[(i-1-t)%d] for t in range(d))
                    total += 1
    raw = {'0':'32132322323123', '1':'32132122123123'}
    for R in range(1,7):
        a = '0'*R + '1' + '0'*R + '1'*R + '0'*(R+1)
        b = a[::-1]
        assert len(a)==4*R+2 and a.count('1')==R+1
        assert suffix(a,b)==R
        assert a[:-R][::-1].startswith('0'+'1'*R)
        assert b[:-R][::-1].startswith('1'+'0'*R)
        for v in range(1,R+2):
            assert counts(a,v) == counts(b,v)
        q = 3
        inv = ['0'*(R+1)+w+'0'*R for w in bits(q)]
        tests = []
        for i,chosen in enumerate(inv):
            u = '11010001'+''.join(inv[:i]+inv[i+1:]+[chosen])
            assert u[:-R].endswith(bits(q)[i])
            for ending in (a,b):
                w = u + ending[::-1]
                W = w + w[::-1]
                word = ''.join(raw[t] for t in w)
                whole = word + word[::-1]
                tests.append((counts(W+W[:R],R+1), counts(word,14*R),
                              counts(whole+whole[:14*R-1],14*R)))
                total += 1
        assert all(t==tests[0] for t in tests)
    print('Parity, reflection, inventory and table controls passed', total)


def information():
    # Conditional resampling on a nonuniform test distribution.
    rows = []
    for i,w in enumerate(bits(7)):
        u = sum(Q(int(b),16**j) for j,b in enumerate(w,1))
        x = Q((i*17+5)%29-13,137) + 3*u
        rows.append((x, x-u/3, x-u, 1+(i*i%11)))
    norm = sum(w for x,y,z,w in rows)
    law = [(x,y,z,Q(w,norm)) for x,y,z,w in rows]
    for j in range(16):
        k = j+8
        for i in (1,2):
            entries = defaultdict(Q)
            ax = defaultdict(Q)
            bb = defaultdict(Q)
            prefix = defaultdict(Q)
            for row in law:
                x,b,p = floor(2**k*row[0]), floor(2**k*row[i]), row[3]
                entries[x,b] += p
                ax[x] += p
                bb[x>>8,b] += p
                prefix[x>>8] += p
            q = {(x,b):p*r/prefix[t] for x,p in ax.items()
                 for (t,b),r in bb.items() if (x>>8)==t}
            assert sum(q.values())==1
            tv = sum(abs(m-entries[t]) for t,m in q.items())/2
            kl = sum(float(m)*log(m/q[t]) for t,m in entries.items() if m)
            assert 2*float(tv)**2 <= kl + 1e-12
            if j==0:
                assert tv>0
    print('Conditional pair resampling checks passed')


scales()
discrete()
information()
