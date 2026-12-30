from math import gcd,lcm,isqrt,prod
from fractions import Fraction as F
from random import Random
from itertools import combinations
r=Random(724)
def rad(n):
    n=abs(n);v=1
    for p in range(2,isqrt(n)+1):
        if n%p==0:
            v*=p
            while n%p==0:n//=p
    return v*n
guards=0
# Physical-row local exact ordinary stock, never claimed whole recurrence.
for _ in range(8000):
    q=r.randrange(1,100);a=r.randrange(0,150)
    if gcd(a,q)!=1:continue
    m=r.randrange(100,3000);x=r.randrange(1,5000)
    E=q*x-a*m
    if not E:continue
    g=gcd(m,x); assert E%g==0
    M=q*g*rad(E//g)
    for k in (-3,-1,0,1,2,7):
        m2=m+k*M;x2=x+k*a*(M//q)
        assert gcd(m2,x2)==g
        guards+=1
# Exact interval range discrepancy and arbitrary forbidden residues across a complete CRT cycle.
intervals=0; cover_tests=0
for primes in [(3,5),(3,7),(5,7),(3,5,7),(5,7,11),(3,5,7,11)]:
    P=prod(primes);rho=prod(F(p-1,p) for p in primes)
    w=F(0);density=F(1)
    for p in primes:w=2*w+density;density*=F(p-1,p)
    f=[F(sum(1 for _ in []))]
    total=0
    for n in range(1,P+1):
         total+=gcd(P,n)==1;f.append(total-rho*n)
    assert max(f)-min(f)<=w
    for _ in range(120):
        residues=[r.randrange(p) for p in primes]
        start=r.randrange(-P,2*P);length=r.randrange(0,P+1)
        n=sum(all(x%p!=a for p,a in zip(primes,residues)) for x in range(start,start+length))
        assert abs(F(n)-rho*length)<=w;intervals+=1
        # Independently test exact tail inequality for true fully-covered small runs.
        rr=len(primes)-1;small=primes[:rr];p=primes[-1]
        density0=prod(F(z-1,z) for z in small);d=F(0)
        for z in small:d=(2*d+1)/F(z-1,z)
        bound=(1+2*d)/(1-F(1,p))
        if n==0:
            assert length<=bound;cover_tests+=1
# Exhaust complete two-prime unit patterns: maximum Delta-nonunit run exactly3.
rank2=[]
for p in (3,5,7,13,31,101,503):
    P=2*p;run=mx=0
    for t in range(1,2*P+1):
        run=run+1 if gcd(P,t)>1 else 0;mx=max(mx,run)
    assert mx==3;rank2.append((p,mx))
# Exhaust small actual seed scalar paths for no-four-A and overflow premise.
literal=0; max_run=0
for R in range(4,120):
    x=1;con=0
    for m in range(1,2000):
        g=gcd(x,m)
        if g==1:x+=m+R;con+=1
        else:x//=g;con=0
        assert con<=3
        assert x<=1+9*(2000+R)
        max_run=max(max_run,con);literal+=1
print({'actual-local-stock-shifts':guards,'arbitrary-residue-intervals':intervals,'true-cover-controls':cover_tests,'rank2-max-runs':rank2,'literal-scalar-rows':literal,'max-grant-run':max_run})