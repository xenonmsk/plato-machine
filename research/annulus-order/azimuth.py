"""Candidate universal exclusion of the second raw defect. Auxiliary scalar boxes only.
Use exact fractions to tabulate restoring force, integer arithmetic for barrier steps.
"""
from fractions import Fraction as F
from math import isqrt, factorial
from functools import lru_cache
import sys
if not __debug__: raise RuntimeError("require assertions")
L=F(20,11);H=F(20,9);I0=F(729,400);B=F('4.034')
S=10**14
def ceildiv(x,y):return -((-x)//y)
def up(x):return ceildiv(x.numerator*S,x.denominator)
def down(x):return x.numerator*S//x.denominator
def root(x):return F(isqrt(down(x*S)),S)
def base(y):return root(1/(1-y))+2*root(1/(1+y/2))
def gl(y):
    val=2*((1+2*y)*root(1/(1+y/2)**3)-root(1/(1-y))-F(1,S))/y
    assert val>-3
    return val
def force(a,b):
    # f >= base(a), g >= gl(b) by convexity and concavity.
    f=base(a);g=gl(b)
    r0=max(F(27,20),f/H)
    r1=min(root(B)+F(1,S),max(f/L,r0))
    if r0>r1:return F(10) # empty by r0>sqrt(B) upper bound
    def K(r):return r*(6*f+g-8*r)-min(F(8,9)*(r*r-I0),F(8,11)*(B-r*r))
    pivot=root((11*I0+9*B)/20)
    # Derivative on [1.35,2.1] below 100 in modulus.
    return min(K(r0),K(r1),K(max(r0,min(r1,pivot))))-F(100,S)
def mulup(a,b):return ceildiv(a*b,S)
def sqrup(a):return isqrt(a*S)+1
def invsup(a):
    assert a>0
    return isqrt((S**3)//a)+1
def cos_hi(x):
    # x in [0,3.1415], integer scaled, even Taylor partial sum through 16
    if x>=31415*S//10000:return S
    t=x*x
    v=0
    for j in range(8,-1,-1):
        v=ceildiv(v*t,S*S)+ceildiv(((-1)**j)*S,factorial(2*j))
    return min(S,v)
def cos_neg_hi(x):
    if x>=31415*S//10000:return S
    t=x*x
    v=0
    for j in range(7,-1,-1):
        v=ceildiv(v*t,S*S)+ceildiv(((-1)**(j+1))*S,factorial(2*j))
    return min(S,v)
EMAX=up(8*B*(H-1))
def energy(a,b,c):
    # y in [a,b], |cos| <= c. Potential bound by convexity in side imbalance.
    d=mulup(c,sqrup(ceildiv(3*(S*S-a*a),4*S)))
    m=S+a//2
    f=invsup(S-b)+invsup(m-d)+invsup(m+d)
    return min(2*mulup(f,f),EMAX)
def cover(N,M,D):
    # independent subintervals for rho and u; force partition coarser
    p=F('.268')
    cap=F('.8661')
    assert 1-3*p*p/(2*(1-p*(1-p)))<cap<F(7,8) and D%8==0
    coeff=[down(force(F(i,D),F(i+1,D))) for i in range(D*7//8)]
    assert 100*min(coeff)>841*S
    print('restoring min, max',min(coeff)/S,max(coeff)/S)
    @lru_cache(maxsize=16384)
    def rate(l,h):return min(coeff[l:h+1])
    worst=(0,0)
    den=M**4
    for j in range(N):
        # rho in [8661*j/(10000*N),8661*(j+1)/(10000*N)]
        lo=8661*j*S//(10000*N); hi=ceildiv(8661*(j+1)*S,10000*N)
        angle=0;z=0
        for n in range(M):
            a=lo*(M*M-(n+1)**2)//(M*M)
            b=ceildiv(hi*(M*M-n*n),M*M)
            k=rate(a*D//S,min(D*7//8-1,b*D//S))
            # z is a lower bound for D_rho(n/M) times S
            e=(M*M-n*n)**2-(M*M-(n+1)**2)**2
            z1=z+(e*k)//den
            m=(z1*M*M)//((n+1)**2)
            if n:m=min(m,z*M*M//(n*n))
            assert m>0
            # squared speed divided by four, times S
            loss=lo**2*n*n*S**3//(M*M*(S*S-a*a)**2)
            def delta(E):
                q=ceildiv(E*S**3,m*(S*S-b*b))-loss
                return ceildiv(2*sqrup(max(0,q)),M)+1
            L0=delta(EMAX)
            ct=max(cos_hi(angle),cos_neg_hi(angle+L0))
            assert 0<=ct<=S
            angle+=delta(energy(a,b,ct))
            z=z1
            if angle>=31415*S//10000:break
        worst=max(worst,(angle,j))
        if (j+1)%max(N//8,1)==0:print('prefix',j+1,'worst',worst[0]/S,'at',worst[1])
    assert worst[0]<31415*S//10000
    print('PASS auxiliary comparison',N,M,D,'bound',worst[0],'/10^14','at',worst[1])
if __name__=='__main__':cover(*map(int,sys.argv[1:]))
