"""Counts on the constructed branch, using the companion radial estimates.
One solution per primitive slope. Independent integer endpoint implementation."""
from math import gcd
from fractions import Fraction as F
import json
assert __debug__
def atan(x):
    lo=sum(F((-1)**i,(2*i+1)*x**(2*i+1)) for i in range(32))
    return lo,lo+F(1,65*x**65)
a,b=atan(5);c,d=atan(239)
M=10**21
PL=int((16*a-4*d)*M)
PU=int((16*b-4*c)*M)+1
assert PU-PL==1
D=10**15
def cube(m,n):
    t=m*D**3//n
    x=1<<((t.bit_length()+2)//3)
    while x**3>t:x=(2*x+t//(x*x))//3
    assert x**3*n<=m*D**3<(x+1)**3*n
    return x,x+1
def eligible(p,n,L):
    lo,hi=cube(2*n*n,3*p*p)
    def clock(u,pi,sign):
        top=2*L*M*D**3-sign*8*p*pi*u**3
        return top>=0 and top**2>=p*p*pi*pi*(D+2*u)**3*D**3
    yes=clock(hi,PU,1)
    maybe=clock(lo,PL,-1)
    assert not yes or maybe
    if not maybe:return [(False,False)]*2
    out=[]
    for sign in (+1,-1):
        core=21*p+sign*38*n
        def passes(bound,den,side):
            return 10**6*n*n*(core*D**2+side*144*p*bound**2)<=36*p**3*(D+2*den)*D
        certain=yes and passes(hi,lo,1)
        possible=maybe and passes(hi,hi,-1)
        assert not certain or possible
        out.append((certain,possible))
    return out
def count(L=10000):
    # d<.022 implies (1+2d)^(3/2) - 8d^3 >= 1
    maxp=2*L*M//PL
    bins=[dict(certain=0,possible=0) for _ in range(2)]
    uncertain=[]; old=0
    for n in range(1,maxp//256+1):
        for p in range(256*n,maxp+1):
            if gcd(p,n)!=1:continue
            if 111*PU*p<=200*M*L and 6*10**6*n*n<=p*p:old+=2
            for index,(lower,upper) in enumerate(eligible(p,n,L)):
                bins[index]['certain']+=lower
                bins[index]['possible']+=upper
                if upper and not lower:uncertain.append((p,n if index==0 else -n))
    plus,minus=bins
    return dict(time=L,kappa='1/1000000',previous_sufficient=old,plus=plus,minus=minus,
          sum_lower=plus['certain']+minus['certain'],sum_upper=plus['possible']+minus['possible'],
          excess_lower=minus['certain']-plus['possible'],excess_upper=minus['possible']-plus['certain'],
          undecided=uncertain)
if __name__=='__main__':print(json.dumps(count(),indent=2))
