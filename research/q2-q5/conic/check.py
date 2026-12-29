"""Finite diagnostics for Nine points on a translated lattice.

These tests do not check Newtonian enclosures or prove the analytic estimates.
Run with python3 -IB check.py.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd
import sys

if __debug__ is False or not sys.flags.isolated:
    raise SystemExit(__doc__)


def row_cost():
    configs = [(a,b,c,9-a-b-c) for a in range(10)
               for b in range(10-a) for c in range(10-a-b)]
    assert len(configs) == 220
    result = {}
    for u in configs:
        k = sum(i*j for i,j in enumerate(u))
        p = sum(comb(i,2) for i in u)
        result[u] = (6*k+p,88*k+17*p,p)
    assert min(t[0] for t in result.values()) == 34
    assert {u:t[2] for u,t in result.items() if t[0]==34} == {
        (8,1,0,0):28, (7,2,0,0):22}
    assert min(t[1] for t in result.values())==550
    assert max(F(16)-6*k-F(16,15)*comb(6-k,2) for k in range(1,7)) == F(-2,3)
    assert F(7,2)+F(8,3)>6 and F(7,2)+2>4
    print('All 220 nine-row error distributions checked.')
    print('Minima 34 and 550, equality powers of b at cost 34 are 28 and 22.')


def parabola():
    # A rational parabola parameterized by t, sheared and translated.
    # Test both orientations for the second and third coordinates.
    total=0
    for k,b,c,s in product((1,3,-2),(-2,1),(-1,2),(-1,1)):
        slope=F(k,5000)
        nodes=[]
        for t in range(-8,10):
            y=slope*t*t+F(c,20)*t+11
            x=t+b*y+F(1,13)
            # t=x-b*s*y' -1/13 for y'=s*y.
            nodes.append((x,s*y,F(t)))
        def dd(it, j=1):
            if len(it)==1:
                return nodes[it[0]][j]
            return (dd(it[1:],j)-dd(it[:-1],j))/(nodes[it[-1]][0]-nodes[it[0]][0])
        assert all(p[0]<q[0] for p,q in zip(nodes,nodes[1:]))
        for i,j,l,m,n in [(0,1,2,3,4),(0,3,6,10,17),(1,2,10,11,12)]:
            B=lambda *q: dd(q)
            E=lambda x,y: dd((x,y),2)
            cs=s*slope
            v=-b*s
            assert B(i,j,l)==cs*E(i,j)*E(i,l)*E(j,l)
            assert B(i,j,l,m)==cs*E(i,j)*v*(B(i,l,m)*E(j,m)+B(j,l,m)*E(i,l))
            terms=[B(i,l,m,n)*E(j,n),B(i,l,m)*v*B(j,m,n),B(j,l,m,n)*E(i,l)]
            assert all(x*v>0 for x in terms)
            assert B(i,j,l,m,n)==cs*E(i,j)*v*sum(terms)
            total+=1
    print('Second, third and fourth divided differences agree in',total,'tests.')


def congruences():
    tested=0
    for prime in (2,3,5,7):
        for j in range(1,10):
            mod=prime**j
            if mod>1024:break
            sub=prime**((j+1)//2)
            assert sub*sub>=mod
            for a,b,d in product(range(-4,5),repeat=3):
                if gcd(gcd(a,b),gcd(d,prime))>1:continue
                roots={t%sub for t in range(mod) if (a*t*t+b*t+d)%mod==0}
                assert len(roots)<=(8 if prime==2 else 2)
                tested+=1
    print('Small prime-power branch tests passed for',tested,'primitive congruences.')


def norm():
    count=0
    for a,b,c,d,e,f in product(range(-2,3),repeat=6):
        disc=b*b-4*a*c
        if not a*disc:continue
        for x,y in [(-2,5),(0,0),(3,-4)]:
            u=disc*y+b*d-2*a*e
            v=2*a*x+b*y+d
            n=(b*d-2*a*e)**2-disc*(d*d-4*a*f)
            g=a*x*x+b*x*y+c*y*y+d*x+e*y+f
            assert u*u-disc*v*v-n==-4*a*disc*g
            count+=1
    print('Affine conic norm identity checked in',count,'examples.')


def close_pairs():
    # Exact quadratic coincidences on an integer lattice test the need
    # to retain diagonal and repeated values in the pair count.
    for r in (8,16,32):
        hist={}
        for x,y in product(range(-r,r+1),repeat=2):
            t=x*x+y*y
            hist[t]=hist.get(t,0)+1
        n=(2*r+1)**2
        pairs=sum(v*v for v in hist.values())
        assert pairs>n and n*n<=pairs*len(hist)
        print('Radial control. Radius',r,'points',n,'ordered close pairs',pairs,
              'distinct values',len(hist))


if __name__=='__main__':
    row_cost()
    parabola()
    congruences()
    norm()
    close_pairs()
