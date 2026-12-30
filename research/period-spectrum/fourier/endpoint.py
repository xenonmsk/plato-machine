"""Validated Fourier residuals for the twelve borderline winding pairs."""
from fractions import Fraction as Q
from math import ceil
if not __debug__: raise ValueError('assertions required')
S=10**26
def up(x,y):return -((-x)//y)
class B:
    # Real Fourier coefficients and l1 radius, all divided by S.
    def __init__(self,a,e=0):
        assert e>=0
        self.a={i:x for i,x in a.items() if x}
        self.e=e
    def norm(self):return sum(map(abs,self.a.values()))
    def centre(self):return B(self.a)
    def star(self):return B({-i:x for i,x in self.a.items()},self.e)
    def shift(self,j):return B({i+j:x for i,x in self.a.items()},self.e)
    def __add__(self,b):
        a=self.a.copy()
        for i,x in b.a.items():a[i]=a.get(i,0)+x
        return B(a,self.e+b.e)
    def __neg__(self):return B({i:-x for i,x in self.a.items()},self.e)
    def __sub__(self,b):return self+(-b)
    def __mul__(self,b):
        a={}
        for i,x in self.a.items():
            for j,y in b.a.items():a[i+j]=a.get(i+j,0)+x*y
        rem=self.e*(b.norm()+b.e)+self.norm()*b.e
        return B({i:x//S for i,x in a.items()},len(a)+up(rem,S))
    def scale(self,f):
        f=Q(f)
        return B({i:(x*f).__floor__() for i,x in self.a.items()},len(self.a)+ceil(abs(f)*self.e))
one=B({0:S})
zero=B({})
def power(x,m):
    # (1+x)^(-m/2), m=1 or 3
    q=Q(x.norm()+x.e,S)
    assert q<Q(1,80)
    t=one
    for j in range(12,0,-1):
        t=one+(x*t).scale(Q(2-m-2*j,2*j))
    # omitted coefficients bounded by j+1; tail from j=13
    return B(t.a,t.e+ceil(S*15*q**13))
def force(x):return power(x,1)*power(x.star(),3)
def pot(x):
    a=power(x,1)
    return a*a.star()
def inv(rhs,b,r,cap):
    # -L, with b the physical frequency of this factor
    # Exact solution has only even modes. Project after rounding.
    rhs=B({j:x for j,x in rhs.a.items() if j%2==0},rhs.e)
    A={}
    error=ceil(rhs.e*cap)
    for j in range(-12,13,2):
        t=j*(1-r)
        if j==0:y=Q(rhs.a.get(0,0),3*b*b)
        else:
            c=Q(3,2)*b*b
            d=t*t*(t*t-b*b)
            y=((t*t-2*t*b+c)*rhs.a.get(j,0)-c*rhs.a.get(-j,0))/d
        A[j]=y.__floor__()
    error+=13+ceil(cap*sum(abs(x) for i,x in rhs.a.items() if abs(i)>12))
    return B(A,error)
def check(p,n,root3):
    r=Q(n,p)
    d=B({0:root3(2*n*n*S**3//(3*p*p))},1)
    l,h=Q(d.a[0],S),Q(d.a[0]+1,S)
    assert 0<abs(r)<Q(1,256) and h<Q(11,1000)
    u=w=zero
    def image(u,w):
        b=(d*(one+u)).shift(1).scale(Q(1,2))
        odd,even=force(w+b),force(w-b)
        inner=force(u)-one+(u+u.star().scale(3)).scale(Q(1,2))
        outer=(odd+even).scale(Q(1,2))-one+(w+w.star().scale(3)).scale(Q(1,2))
        return (inv(inner+(d*d*(odd-even)).shift(-1).scale(Q(1,2)),1,r,2),
                inv(outer.scale(r*r),r,r,1/(3*r*r)))
    for _ in range(6):
        a,b=image(u,w)
        u,w=a.centre(),b.centre()
    U=Q('1.23')*l**3
    W=Q('.0875')*l**2
    assert u.norm()<S*U and w.norm()<S*W
    a,b=image(u,w)
    err=((a-u).norm()+a.e)/(S*U)
    err=max(err,((b-w).norm()+b.e)/(S*W))*Q(100,89)
    u=B(u.a,ceil(err*S*Q('1.23')*h**3))
    w=B(w.a,ceil(err*S*Q('.0875')*h**2))
    b=(d*(one+u)).shift(1).scale(Q(1,2))
    V=pot(u)+d*(pot(w+b)+pot(w-b))
    V=B({j:x for j,x in V.a.items() if j%2==0},V.e)
    V=(V+V.star()).scale(Q(1,2))
    assert all(V.a.get(-j,0)==x for j,x in V.a.items())
    assert 4*V.a[2]>sum(i*i*abs(x) for i,x in V.a.items() if i>2)
    M=V.a[0]
    # The centre is decreasing on [0,pi/2]. Bound actual extrema with the uniform error.
    peak=sum(V.a.values())
    low=sum(x*(1 if j%4==0 else -1) for j,x in V.a.items())
    e=V.e
    assert peak>low>e
    k0=max(Q(M-e,low+e)-1,1-Q(M+e,peak-e))
    k1=max(Q(M+e,low-e)-1,1-Q(M-e,peak+e))
    assert 0<k0<=k1 and (k1<=Q(1,10**6) or k0>Q(1,10**6))
    return k0,k1
