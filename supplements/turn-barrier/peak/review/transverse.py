"""Alternative arithmetic for the 0.18 large-radius test.
The peak comparison uses no square roots and a weaker bound on V.
"""
from fractions import Fraction as F
from math import isqrt
if not __debug__: raise RuntimeError("Enable assertions")
L,H=F(100,59),F(100,41)
A=F(6,5)
def V(x,a):
    assert x>0 and 0<a<2*x
    return 2*x/(x*x-(a/2)**2)
def upper(z):
    return F(-((-10**5*z)//1),10**5)
def velocity(z):
    t=F(isqrt(z*10**6//1),1000)
    assert 0<t and t*t<=z
    return t
def descent():
    assert 3/L==F('1.77')
    assert 1/A+V(F('3.1'),3/L)<L
    assert 1/A+V(F('2.5'),A)<L
    assert V(F('2.5'),A)<1
    assert (H-1/F('.53'))**2*(F('3.5')**2+A*A/4)<4
    z=t=F(0)
    for k in reversed(range(50,112)):
        l=F(k,20);u=l+F(1,20)
        if u<=F('3.5'):t+=(u-l)/velocity(z)
        P=3-F(9,8)*(A/l)**2-F(9,16)/(l*(1-V(l,A)))
        assert P>0
        z+=2*P*(1/l-1/u)
    x=F(2,3)*F('3.5')**2+F('.53')**2/2-9/H**2
    y=F(2,3)*F('2.5')**2+A**2/2-9/H**2
    assert x>y>0
    q=F('.769')**2
    assert x-y-q>0 and (x-y-q)**2>4*q*y and t*t*(H-2)<q
    assert t<F('1.14386')
    print('descent time below 1.14386')
def peak():
    gaps=[]
    for j in range(310,560):
        m,n=F(j,100),F(j+1,100)
        offset=F('.35') if j<320 else F('.26') if j<380 else F('.15') if j<440 else F('.08')
        l=m-offset
        assert l>F('2.5')
        a=A
        for _ in range(5):
            assert L>V(l,a)
            a=min(a,upper(1/(L-V(l,a))))
        d=(a/2)**2
        C=l/(l*l-d)**2
        # 2/sqrt(l^2+d) >= 2/l - d/l^3.
        q=1-V(n,a)+V(l,a)-2/l+d/l**3
        X=1/(2*a)-d*C-F('.005')
        assert X>max(0,q) and X*(X-q)>F(3,16)/l**2
        B=3*(l*l+d)/(l*l-d)**2
        gap=offset-B*F(22,7)**2*a**3/16
        assert gap>F('.005')
        gaps.append(gap)
    assert len(gaps)==250 and min(gaps)>F('.01911')
    print('250 peak strips. Lower margins 0.005 in energy and 0.01911 in radius')
def sizes():
    q=F('2.63')**2
    for R,a in [('2.8','1.77'),('3','1.06'),('3.1','1')]:
        assert 2*F(R)**2/3+F(a)**2/2<q
    for R,a,b in [('2.8','1.77','1.2'),('2.8','1.2','1.06'),('3','1.06','1')]:
        assert 1/F(b)+V(F(R),F(a))<L
if __name__=='__main__':
    descent();peak();sizes()
    print('PASS')
