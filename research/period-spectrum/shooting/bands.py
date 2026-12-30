"""A paired sufficient test for the supplementary reconstruction."""
from math import isqrt
from envelope import cube, D, M, PU
scale=10**26
def bands(p,n):
    l,u=cube(2*n*n,3*p*p)
    Z=10*D**5
    lo=Z+20*l*D**4+(10*l**3*D**2)//12-21*u**5
    hi=Z+20*u*D**4+(10*u**3*D**2+11)//12+21*u**5
    def rt(z):return isqrt(scale**2*p*p*z**3//Z**3)
    assert n*256<=p
    m=p-n;b=8*m*(4*m*m-p*p);a=3*m*(4*m*m-p*p)+6*p*p*(p+m)
    # d^3 (A(r)+2.8d^2) <= M_min/1000001
    criterion=1000001*2*u**3*(5*a*D**2+14*b*u*u)<=b*lo
    theory=(p*PU)**2*hi**3<=(20000*M)**2*Z**3 and (criterion or 7*n*n*10**6<=12*p*p)
    # 2T/pi = p((1+2d)^(3/2) +/- 8d^3).
    def aux(x):return isqrt(scale**2*p*p*(D+2*x)**3//D**3)
    err=8*u**3*p*scale//D**3+1
    return theory,(rt(lo),rt(hi)+1),(aux(l)-err,aux(u)+1+err)
