"""Directed rational checks for narrow.md. No trajectory inputs."""
from fractions import Fraction as Q
from math import isqrt
if not __debug__: raise RuntimeError("Enable assertions")
L,H=Q(100,59),Q(100,41)
pi=Q(22,7)
I0=9/H**2
A0=Q(6,5)
def V(r,A):return 2*r/(r*r-A*A/4)
def floorroot(x):return Q(isqrt(int(x*10**16)),10**8)
def ceilroot(x):return floorroot(x)+Q(1,10**8)
def up(x):return Q(x*10000//1+1,10000)
def pressure(r,A):
    return 3-9/(16*(1-V(r,A))*r)-9*A*A/(8*r*r)
def barrier():
    A=3/L
    assert A==Q('1.77')
    assert 1/A0+V(Q('3.10'),A)<L
    assert 1/A0+V(Q('2.5'),A0)<L
    assert A0/(2*Q('2.5'))<Q('.3')
    assert pressure(Q('2.5'),A0)>0
    assert Q('.53')**-1+2/ceilroot(Q('3.5')**2+A0*A0/4)>H
    Z=T=Q(0)
    for i in range(55,24,-1):
        l=Q(i,10); u=l+Q(1,10)
        if i<35:T+=(u-l)/floorroot(Z)
        Z+=2*pressure(l,A0)*(1/l-1/u)
    drop=floorroot(Q(2,3)*Q('3.5')**2+Q('.53')**2/2-I0)-ceilroot(Q(2,3)*Q('2.5')**2+A0*A0/2-I0)
    assert T<Q('1.154') and drop>Q('.769')
    assert Q('1.154')**2*(H-2)<Q('.769')**2
    print('descent upper time',float(T),'lower drop',float(drop))
def peak():
    gaps=[]
    for i in range(310,560,2):
        m,n=Q(i,100),Q(i+2,100)
        offset=Q('.35') if i<320 else Q('.26') if i<380 else Q('.15') if i<440 else Q('.08')
        r=m-offset
        assert r>Q('2.5')
        A=A0
        for _ in range(6): A=min(A,up(1/(L-V(r,A))))
        b=A*A/4
        c=r/(r*r-b)**2
        q=1-V(n,A)+V(r,A)-2/ceilroot(r*r+b)
        g=Q(3,4)/r**2
        K=(q+ceilroot(q*q+g))/2+b*c
        F=3*(r*r+b)/(r*r-b)**2
        d=offset-F*pi*pi*A**3/16
        gap=1/(2*A)-K
        assert min(d,gap)>Q('.005'),(i,float(d),float(gap))
        gaps.append((d,gap,i))
    print(len(gaps), 'peak strips, lower margins',float(min(t[0] for t in gaps)),float(min(t[1] for t in gaps)))
def inertia():
    A=3/L
    assert Q(2,3)*Q('2.8')**2+A*A/2<Q('2.63')**2
    assert 1/A0+V(Q('2.8'),A)<L
    assert 1/Q('1.06')+V(Q('2.8'),A0)<L
    assert Q(2,3)*Q('3')**2+Q('1.06')**2/2<Q('2.63')**2
    assert 1+V(Q('3'),Q('1.06'))<L
    assert Q(2,3)*Q('3.1')**2+Q('1')**2/2<Q('2.63')**2
    print('inertia upper 2.63 verified')
if __name__=='__main__':barrier();peak();inertia()
