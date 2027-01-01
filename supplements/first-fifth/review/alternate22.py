"""Independent scalar replay of the radius test at k=11/50. No trajectory input.
Positive spin, lower C, upper caps, and every clearance are exact rational tests.
"""
from fractions import Fraction as F
from math import isqrt
if not __debug__: raise RuntimeError('Assertions required')
L,H=F(100,61),F(100,39)
H2=H-2
I0=9/H**2
A0=F(27,20)
P=F(49,20)
Vmax=F(31,20)
pi=F(22,7)
grid=10**8
def low(x):
    return F(x*grid//1,grid)
def high(x):
    return -low(-x)
def lower_root(x):
    assert x>0
    return F(isqrt((x*grid**2)//1),grid)
def upper_root(x):
    return lower_root(x)+F(1,grid)
def V(x,a):
    assert x>a/2>0
    return 2*x/(x*x-a*a/4)
def pressure(x):
    return 3-F(9,8)*(A0/x)**2-F(9,16)/(x*(1-V(x,A0)))
def initial():
    a=3/L
    assert a==F('1.83')
    assert V(3,a)+1/A0<L and 1/A0+V(P,A0)<L and V(P,A0)<1
    assert A0/(2*P)<F('.3') and pressure(P)>0
    h=F(1,20)
    v2=F(0);t=F(0)
    for i in range(199,49,-1):
        m=i*h;n=m+h
        if n<=4:t+=h/lower_root(v2)
        v2=low(v2+2*pressure(m)*h/(m*n))
    q=t*t*H2
    x=F(32,3)-I0; y=F(25,6)+A0*A0/2-I0
    assert y>0 and x-y-q>0 and (x-y-q)**2>4*q*y
    for R,A in [(F(3),a),(F('3.40'),A0)]:
        assert F(2,3)*R*R+A*A/2<F('2.94')**2
    print('descent time at most',high(t))
def cap(r):
    a=A0
    for _ in range(6):
        assert L>V(r,a)
        a=min(a,high(1/(L-V(r,a))))
    return a
def peak(m,n,d):
    l=m-d
    assert l>P
    a=cap(l)
    c=a*a/4
    # Tighter direct rational verification of positive-root and F estimates.
    v=F(2,1)/upper_root(l*l+c)
    assert v*v*(l*l+c)<=4
    q=1+V(l,a)-V(n,a)-v
    k=c*l/(l*l-c)**2
    X=high((q+upper_root(q*q+F(3,4)/l**2))/2)
    assert X>max(q,0) and X*(X-q)>=F(3,16)/l**2
    return a,high(X+k),3*(l*l+c)/(l*l-c)**2
def quarter():
    D=[(F('3.80'),F('.26')),(F('4.30'),F('.15')),(F('4.70'),F('.08')),(F('4.96'),F('.056'))]
    for i in range(680,992):
        m=F(i,200);n=F(i+1,200)
        d=next(e for limit,e in D if n<=limit)
        a,B,acc=peak(m,n,d)
        assert 2*B*a<1 and acc*pi*pi*a**3<16*d
    print('312 quarter-phase cells')
def descend(m,n):
    d=F(11,40)
    a,B,acc=peak(m,n,d)
    assert acc*pi*pi*a*a<8*B*d
    assert 1<2*a*B<2
    assert 1-V(m-d,a)>F(21,50)
    b=lower_root(4*a*(1-B*a))
    C=low(1-2/m+3*b*b/(16*n*n))
    assert b>0
    N=183
    for i in range(N):
        # The same M lies in [m,n] throughout. Bound the exact row width.
        l=m-(m-P)*F((i+1)**2,N*N)
        h=n-(n-P)*F(i*i,N*N)
        width=(n-P)*F(2*i+1,N*N)
        assert P<=l<h and width>0
        a=cap(l)
        c=a*a/4
        k=3-F(9,16)/(l*F(21,50))-F(9,2)*c/(l*l)
        assert k>0
        dt=upper_root(2*h*n*(n-P)/k)/N
        loss=high(F(3,2)*a*a*l/(l*l-c)**2*dt)
        b-=loss
        # Exact integral in radius of the pressure shortfall.
        pressure_loss=c*(l**-3-(l+width)**-3)
        C=low(C-pressure_loss-F(3,8)*Vmax*loss/l**2)
        assert b>0 and C-V(l,a)+2/l>F(21,50)
    assert C-V(P,A0)+2/P>F(21,50)
    return b,C
def end_grid():
    # Physical time cells of length 0.0075. T>2, not merely T>1.
    assert F(2,3)*P*P-I0>4*H2
    sx,sy=F('2.51'),F('2.17')
    assert 4*(H-1)<sx*sx and 3*(H-1)<sy*sy
    assert 1/H==F('.39') and 1/H>F('.15')*sx
    assert P-sy*F('.15')>(A0+F('.15')*sx)/2
    h=F(3,400)
    out=[]
    for i in range(240):
        l=1/H+F(i,250);u=l+F(1,250)
        M=upper_root(4*H2*(F(2,3)*P*P+u*u/2-I0))
        gain=F(0)
        for t in (k*h for k in range(1,21)):
            assert t<=F('.15')
            U=1/(l-t*sx)+V(P-t*sy,u+t*sx)
            gain+=h*(2-t)*max(H-U,0)
        out.append((l,u,high(M-gain)))
    assert out[-1][1]==A0
    return out
def full():
    initial();quarter();table=end_grid()
    worst=10;empty=0;feasible=0
    assert F(21,50)*Vmax**2>1
    for i in range(168):
        m=F('4.96')+F(3*i,100)
        n=m+F('.03')
        b,C=descend(m,n)
        v0=3*(C-1+2/P);factor=F(9,16)/P**2
        # Use squared test to remove dependency on terminal square root.
        assert (v0-factor*Vmax**2)*(4*P/3)**2>Vmax**2
        vs=(v0-factor*b*b)*(4*P/3)**2
        for a,A,budget in table:
            e=C-V(P,A)+2/P
            assert e>F(21,50)
            us=4*A-4*a*a*e-b*b
            if us<0:empty+=1;continue
            feasible+=1
            # Prove sqrt(vs)>budget+sqrt(us) by two exact squares.
            assert budget>0 and vs-us-budget*budget>0
            assert (vs-us-budget*budget)**2>4*budget*budget*us
            worst=min(worst,lower_root(vs)-budget-(upper_root(us) if us else 0))
    assert n==10 and empty+feasible==168*240
    print('168 apex cells, 183 descending radial steps, 240 terminal gap intervals')
    print('empty',empty,'remaining',feasible,'minimum positive lower margin',worst)
    print('PASS')
if __name__=='__main__':full()
