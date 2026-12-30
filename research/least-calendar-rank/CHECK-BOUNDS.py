from fractions import Fraction as F
from math import gcd,isqrt
from hashlib import sha256
import json
# Rational interval Euclidean recursion, no Stern-Brocot implementation.
def minimal(l,u):
    stack=[]
    while True:
        assert 0<=l and (u is None or l<=u)
        z=(l.numerator+l.denominator-1)//l.denominator
        if u is None or F(z)<=u:
            v=F(z);break
        a=l.numerator//l.denominator
        assert u.numerator//u.denominator==a
        stack.append(a)
        l,u=1/(u-a),(None if l==a else 1/(l-a))
    for a in reversed(stack):v=F(a)+1/v
    return v
out=[]
for R in range(4,9):
    x=1;D=1;H=0
    for m in range(1,4096):
        g=gcd(m,x)
        if g>1:x//=g;D*=g
        else:x+=R+m;H+=D
    lo=F(H,D); hi=F(H+6,D)
    z=minimal(lo,hi); assert lo<=z<=hi
    out.append(dict(R=R,X=x,G=str(D),V=str(H),min_num=str(z.numerator),min_den=str(z.denominator),bits=z.denominator.bit_length(),den_sha256=sha256(str(z.denominator).encode()).hexdigest()))
# Check exact arbitrary-prime bounds and independently list primes.
primes=[]
for n in range(3,1000,2):
    if all(n%d for d in range(2,isqrt(n)+1)):
         primes.append(n)
covers=[]
for K,r,kind in [(80,3,'IE'),(80,3,'range'),(100,4,'range')]:
    rho=F(1);W=F(0)
    for p in primes[:r]:
        W=2*W+rho;rho*=F(p-1,p)
    D=(F(2**r-1) if kind=='IE' else W)/rho
    S=sum((F(1,p) for p in primes[r:K-1]),F(0))
    N=(K-1-r+(K-r)*D)/(1-S)
    t=N.numerator//N.denominator
    assert 0<=S<1
    covers.append(dict(K=K,r=r,kind=kind,D=str(D),rho=str(rho),tail=str(S),exact=str(N),floor=t,J=2*t+2,Rcap=2*t+7))
# Rank2 independent tiny exact witnesses by factoring raw with trial division.
r2=[]
for R in range(4,10):
    M=1;x=1;pbank={}
    while len(pbank)<5:
         g=gcd(M,x)
         if g==1:x+=M+R
         else:
             v=g
             for p in range(2,isqrt(v)+1):
                 if v%p==0:
                     pbank.setdefault(p,M)
                     while v%p==0:v//=p
             if v>1:pbank.setdefault(v,M)
             x//=g
         M+=1
    r2.append(dict(R=R,witnesses=list(pbank.items())))
print(json.dumps(dict(date=out,covers=covers,rank2=r2)))