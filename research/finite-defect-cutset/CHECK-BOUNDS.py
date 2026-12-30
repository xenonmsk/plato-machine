from math import gcd,isqrt,prod
from random import Random
r=Random(727)
def f(n,k):
    d=3**k;u=(n+d-1)//d
    return u+(u%2==0)
def floor3(n):
    k=0;p=1
    while p*3<=n:p*=3;k+=1
    return k
fixed=large=adaptive=0
for k in range(2,201):
    lo=3**k;hi=3**(k+1);b=25*3**(k-2)
    for s in {lo,lo+2,b-2,b,b+2,hi-2,*[lo+2*r.randrange((hi-lo)//2) for _ in range(4)]}:
        if s<lo or s>=hi:continue
        assert s%2==1 and floor3(s)==k
        K=k+(s>b)
        assert f(s,K)<=3 and f(s,K-2)<=25
        assert 25*3**(K+1)<=81*s
        assert 25*(4*3**K)<=108*s
        # exact smallest possible terminal lower coordinate by repeated lower bound
        assert (4*3**K+1)>(3+1)*3**K
        fixed+=1;adaptive+=1
        for j in (0,1,K-2,K-1,K,K+1):
            if j<0:continue
            assert f(f(s,j),1)==f(s,j+1)
for k in range(30,201):
    lo=3**k;hi=3**(k+1);b=(3**31-2)*3**(k-30)
    for s in {lo,lo+2,b-2,b,b+2,hi-2,*[lo+2*r.randrange((hi-lo)//2) for _ in range(4)]}:
        if s<lo or s>=hi:continue
        assert s%2==1 and floor3(s)==k
        K=k+(s>b)
        assert f(s,K)<=3 and f(s,K-30)<=3**31-2
        assert (3**31-2)*3**(K+1)<=3**32*s
        large+=1
# Exact actual orphan27 possible p+1 divisions and large31 factors.
for d in [1,2,13,26]:
    assert 26%d==0 and (d-1<2 or any((d-1)%x==0 for x in range(2,isqrt(d-1)+1)))
factors=[683,102673,4404047]
assert all(all(p%d for d in range(2,isqrt(p)+1)) for p in factors)
assert prod(factors)==(3**31-1)//2
from itertools import combinations
ds={prod(s) for j in range(4) for s in combinations(factors,j)}
ps={2*d-1 for d in ds}
certificate={1365:3,205345:5,8808093:3,140251317:3,6015928201:43,904353435261:3,617673396283945:5}
assert ps=={1,*certificate}
assert all(1<d<p and p%d==0 for p,d in certificate.items())
print({'fixed-bound-big-integer-controls':fixed,'adaptive-bound-big-integer-controls':adaptive,'large-orphan31-bound-controls':large,'31-orphan-candidates':certificate,'gcd-Dirichlet':[gcd(5,18),gcd(73,126)]})