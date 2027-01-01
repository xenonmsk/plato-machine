"""Directed rational certificate. No trajectory samples or integration library."""
from fractions import Fraction as Q
from math import isqrt
from collections import Counter
if not __debug__:
    raise RuntimeError("run with assertions")
N=10**8
def down(x):return Q((x.numerator*N)//x.denominator,N)
def up(x):return -down(-x)
def lower_sqrt(x):return Q(isqrt((x.numerator*N*N)//x.denominator),N)
def upper_sqrt(x):return lower_sqrt(x)+Q(1,N)

H=Q(2000,499)
L=Q(2000,1501)
h=1/H
R=Q('2.2')
s0=Q('1.573')
ymax=Q('3.01')
xmax=Q('3.5')
c=Q(1,2)
A=Q('1.2')
B=A*A/4
J=Q('.675')
def constants():
    assert 3*(H-1)<ymax**2 and 4*(H-1)<xmax**2
    assert 2/(501-3/L)<Q(1,6)
    assert 501-A/2>500
    assert Q(9,16)*A==J
    assert A/(2*R)<Q('.3')
    assert 3-R**(-1)*J-Q(9,2)*B/R**2>0
    S=2/R-B/R**3-J/(3*R**2)-Q(2,500)
    V=2*R/(R*R-B)
    assert 1+S-V>1/A and 3*S>s0*s0
    assert 1/Q('.31')+2/R-B/R**3>H
    assert Q('1.76')*A**3<4
    assert A*A>A
    assert R*R*Q(2,3)-9/H**2>H-2
    assert Q(3,2)*R/(R*R-B)**2<Q('.165')
    assert 2*R/(R*R-B)**2<Q('.22')
    assert (A-h)/c*ymax<500-R

def check(p,q,u,U,dt):
    # a in [p,q], inward product -a da/dt in [u,U] with dR/dt >0.
    W=p*p; Z=q*q
    M=2*upper_sqrt((H-2)*(R*R*Q(2,3)+Z/2-9/H**2))
    va=up((U+M)/(4*R/3))
    if va<s0:return "virial"
    h1=up(2*R/(R*R-Z/4)-1-s0**2/3)
    assert h1<0
    bm=up((4*q+4*W*h1-max(0,u,-U)**2)/(1+Q(3,4)*W/R**2))
    if bm<0:return "energy"
    h0=down(2/upper_sqrt(R*R+Z/4)-1-va**2/3-Q(3,16)*bm/R**2)
    if u>q*c:
        b=upper_sqrt(bm)+Q('.165')*(q**3-h**3)/(3*c)
        g=(u/q)**2-b*b*(1/h**2-1/q**2)+4*(1/h-1/p)-Q('.22')*(q**2-h**2)
        if g>c*c:return "radial"
    # Backward comparison, local time s>=0 running inward from R=2.2.
    r0=R;lost=Q(0);d0=2*u;d1=2*U;s=Q(0)
    while r0>1 and s+dt<=1:
        r=r0-ymax*dt
        al=max(h,lower_sqrt(W)-xmax*dt)
        ah=upper_sqrt(Z)+xmax*dt
        if r-ah/2<Q('.35'):break
        V=2*r/(r*r-ah*ah/4)
        lost=down(lost+2*dt*(1-s-dt)*max(0,H-V-1/al))
        if lost>U+M-4*R*s0/3:return "deficit"
        C=up(r/(r*r-ah*ah/4)**2)
        h0=down(h0-dt*xmax*ah*C)
        h1=up(h1+dt*xmax*ah*C)
        dd0=down(max(-4/al,8*h0+4/ah)-2*ah*ah*C)
        dd1=up(min(8*h1+4/al,8*(H-1)-4/ah)+4*ah*ah*C)
        W=max(h**2,down(W+d0*dt+dt*dt*dd0/2))
        Z=up(Z+d1*dt+dt*dt*dd1/2)
        if Z<W:return "empty"
        d0=down(d0+dd0*dt);d1=up(d1+dd1*dt)
        acc=up(3*(r*r+ah*ah/4)/(r*r-ah*ah/4)**2)
        r0=down(r0-dt*va-dt*dt*acc/2)
        va=min(ymax,up(va+dt*acc))
        s+=dt
    return None

def prove():
    constants()
    stack=[(Q('.31'),A,-A,A,0)]
    counts=Counter();deep=0
    while stack:
        p,q,u,U,d=stack.pop()
        result=check(p,q,u,U,Q(1,100) if d<8 else Q(1,250))
        if result is not None:
            counts[result]+=1
            deep=max(deep,d)
            continue
        assert d<14,(p,q,u,U)
        a=(p+q)/2;b=(u+U)/2
        for l,r in [(p,a),(a,q)]:
            for i,j in [(u,b),(b,U)]:
                stack.append((l,r,i,j,d+1))
    print("All cells excluded. H =",H,"max depth",deep,"leaves",sum(counts.values()),counts)
if __name__=="__main__":prove()
