"""An all-time inertia obstruction. Pure exact rationals. No H1 root data or pilots."""
from math import isqrt
from fractions import Fraction as Q
import sys
if not __debug__: raise RuntimeError
def upper_sqrt(x):
    return Q(isqrt((x.numerator*10**24)//x.denominator)+1,10**12)
def V(r,a):return 1/(r-a/2)+1/(r+a/2)
def upper_U(r,a):return 1/a+V(r,a)
L,H=Q(20,11),Q(20,9)
rmin=Q('2.17')
B=Q(25,6)
C=Q(33,20)
r,a0=Q('2.04'),Q('1.45')
assert Q(2,3)*r*r+C*C/2<B
assert max(upper_U(r,a0),upper_U(r,C))<L
r=Q('2.15')
assert Q(2,3)*r*r+a0*a0/2<B
a0=Q('1.26')
assert max(upper_U(r,a0),upper_U(r,C))<L
assert Q(2,3)*rmin*rmin+a0*a0/2<B
assert upper_U(rmin,a0)<L
assert 9-3*a0/(2*rmin)-6*(a0/(2*rmin))**2>0
def cap(r):
    # The search proposes a value. The final strict checks are the proof.
    low=Q('0.45')
    high=a0
    for _ in range(16):
        t=(low+high)/2
        if upper_U(r,t)<L:high=t
        else:low=t
    assert 0<high<=a0 and upper_U(r,high)<L and upper_U(r,a0)<L
    return high
def gravity(u):
    v=1+u*u
    return 3/(v*upper_sqrt(v))
def av(r,w,A):
    # Lower bound on -R'' on [r,w].
    assert 1+2*A*(V(r,A)-1)>0
    c=(gravity(A/(2*r))-Q(9,4)*(L-1)*A*A/r)/(w*w)
    assert c>0
    return c
def proof(step):
    end=Q(2,3)*rmin**2+cap(rmin)**2/2
    r=rmin;n=0;c=Q(10);worst=10
    while r<5:
        w=min(r+step,Q(5))
        A=cap(r)
        c=min(c,av(r,w,A))
        # If R(0) is in this bin, use U(0)<=2 and the I'' bound.
        lo=1/(2-2/upper_sqrt(w*w+A*A/4))
        lower=max(B,Q(2,3)*r*r+lo*lo/2)
        upper=end+4*(w-rmin)/(11*c)
        if lower-upper<worst:
            worst=lower-upper; at=(r,w,c,lower,upper)
        r=w;n+=1
    print('comparison',n,'bins, min difference',float(worst),'near',*[float(q) for q in at])
    assert worst>Q('0.008')
if __name__=='__main__':
    proof(Q(1,1000))
def consequences():
    r=Q(71,100)
    low=1/r+2/upper_sqrt((3*B-r*r)/2)
    assert low>H
    # shape and diameter. s=lambda(1-lambda) at syzygy
    assert 2*B<Q(289,100)**2
    s0=Q(13,50)*(1-Q(13,50))
    assert Q(2,3)*(1-s0)*(1+1/s0)**2>B*H**2
    # bound the smaller of the two alpha inequalities
    M=Q(729,400);i=(11*M+9*B)/20
    cap=Q(2,9)*(1-M/i)
    assert cap==Q(2,11)*(B/i-1) and cap<Q('0.29')**2
    # transverse oscillation: the two orderings in one comparison
    V=Q('.66'); t=Q('.62')
    assert 3*(V*t)**2<r*r
    width=Q(11,8)
    beta2=2*(L-1)-cap-Q(2,3)*V**2
    u0=Q('1.16')
    assert (u0+upper_sqrt(cap/2))**2 < Q(3,2)*beta2
    horiz=width-u0*t-(t*t/(2*width**2))*(1-(V*t)**2/(2*r*r))
    assert horiz>0 and horiz**2<r*r-(V*t)**2
    rate=Q(116,125)*Q(9,4)*V
    assert rate>Q('1.378')
    # gamma_i=1/r_i in [1/2.89,1/.71], sum <= H. Corners give maximum sum cubes.
    floor=Q(100,289)
    mid=H-floor-1/r
    assert floor<mid<1/r
    assert 2*(floor**3+mid**3+(1/r)**3)<Q(25,4)
    x=Q('.54')*Q(5,4)
    assert rate*Q(5,2)*(1-x*x/2+x**4/24-x**6/720)>Q(17,4)*(x-x**3/6+x**5/120)
    print('r > .71, lambda > .26, |alpha| < .29, v > .66, |A derivative| > 1.378, DT > .54')
if __name__=='__main__': consequences()
