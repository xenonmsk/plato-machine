"""Directed rational checks. No shooting or trajectory integration."""
from fractions import Fraction as Q
from math import isqrt
if not __debug__: raise RuntimeError("Enable assertions")
L,H=Q(100,61),Q(100,39)
pi=Q(22,7)
I0=9/H**2
A0=Q('1.35')
P=Q('2.45')
unit=10**9
def dn(x):return Q((x*unit)//1,unit)
def up(x):return -dn(-x)
def lower(x):return Q(isqrt((x*unit**2)//1),unit)
def upper(x):return lower(x)+Q(1,unit)
def V(r,A):return 2*r/(r*r-A*A/4)
def pressure(r,A):return 3-9/(16*(1-V(r,A))*r)-9*A*A/(8*r*r)
def barrier():
    A=3/L
    assert A==Q('1.83')
    assert 1/A0+V(3,A)<L
    assert 1/A0+V(P,A0)<L and V(P,A0)<1
    assert A0/(2*P)<Q('.3')
    assert pressure(P,A0)>0
    Z=T=Q(0)
    for i in range(99,24,-1):
        l=Q(i,10); u=l+Q(1,10)
        if i<40:T+=(u-l)/lower(Z)
        Z+=2*pressure(l,A0)*(1/l-1/u)
    drop=lower(Q(2,3)*16-I0)-upper(Q(2,3)*Q('2.5')**2+A0*A0/2-I0)
    assert T<Q('1.443') and drop>Q('1.12')
    assert Q('1.443')**2*(H-2)<Q('1.12')**2
    print('descent upper time',float(T),'lower drop',float(drop))
    assert Q(2,3)*3**2+A*A/2<Q('2.94')**2
    assert Q(2,3)*Q('3.4')**2+A0**2/2<Q('2.94')**2

def cap(r):
    A=A0
    for _ in range(5):A=min(A,up(1/(L-V(r,A))))
    return A
def peak(m,n,offset):
    r=m-offset
    assert r>P
    A=cap(r)
    c=A*A/4
    q=1-V(n,A)+V(r,A)-2/upper(r*r+c)
    B=up((q+upper(q*q+Q(3,4)/r**2))/2+c*r/(r*r-c)**2)
    F=3*(r*r+c)/(r*r-c)**2
    return A,B,F
def quarter():
    gaps=[]
    for i in range(340,496):
        m,n=Q(i,100),Q(i+1,100)
        offset=Q('.26') if i<380 else Q('.15') if i<430 else Q('.08') if i<470 else Q('.056')
        A,B,F=peak(m,n,offset)
        d=offset-F*pi*pi*A**3/16
        gap=1/(2*A)-B
        assert min(d,gap)>Q('.0005'),(i,float(d),float(gap))
        gaps.append((d,gap,i))
    print(len(gaps), 'quarter strips, lower margins',float(min(t[0] for t in gaps)),float(min(t[1] for t in gaps)))
def shell(m,n,N=160):
    r=m-Q('.275')
    A,B,F=peak(m,n,m-r)
    assert 2*B*A>1 and F*pi*pi*A*A/(8*B)<m-r
    b=lower(4*A*(1-B*A))
    C=dn(1-2/m+3*b*b/(16*n*n))
    assert 1-V(r,A)>Q('.42')
    # a upper bounds, radial speed integration, spin and energy transfer
    for i in range(N):
        l=dn(m-(m-P)*Q((i+1)**2,N*N))
        t=up(n-(n-P)*Q(i*i,N*N))
        A=cap(l)
        c=A*A/4
        k=dn(3-9/(16*Q('.42')*l)-9*c/(2*l*l))
        dt=up(upper(2*n*t*(n-P)/k)/N)
        db=up(Q(3,2)*A*A*l/(l*l-c)**2*dt)
        b-=db
        C=dn(C-3*A*A/(4*l**4)*(n-P)*Q(2*i+1,N**2)-Q(3,8)*Q('1.55')*db/l**2)
        assert C-V(l,A)+2/l>Q('.42') and b>0
    return b,C
def endtable(N=200):
    assert Q('.42')*Q('1.55')**2>1
    assert 4*(H-1)<Q('2.51')**2 and 3*(H-1)<Q('2.17')**2
    assert Q(2,3)*P**2-I0>H-2
    assert P-Q('2.17')*Q('.15')>(A0+Q('2.51')*Q('.15'))/2
    assert 1/H-Q('2.51')*Q('.15')>0
    out=[]
    for i in range(39*N//100,135*N//100):
        p,q=Q(i,N),Q(i+1,N)
        M=2*upper((H-2)*(Q(2,3)*P*P+q*q/2-I0))
        gain=Q(0)
        for j in range(1,16):
            t=Q(j,100)
            gain+=Q(2,100)*(1-t)*max(0,H-1/(p-Q('2.51')*t)-V(P-Q('2.17')*t,q+Q('2.51')*t))
        out.append((p,q,dn(gain-M),up(V(P,q)-2/P)))
    return out
def prove():
    barrier()
    quarter()
    table=endtable()
    margins=[]
    for i in range(496,1000,4):
        b,C=shell(Q(i,100),Q(i+4,100))
        v2=3*(C-1+2/P)-Q(9,16)*Q('1.55')**2/P**2
        assert v2>0 and Q('1.55')<4*P*lower(v2)/3
        v=lower(3*(C-1+2/P)-Q(9,16)*b*b/P**2)
        for p,q,budget,offset in table:
            u2=4*q-4*p*p*(C-offset)-b*b
            if u2<0:continue
            margin=budget+4*P*v/3-upper(u2)
            assert margin>0,(i,p,float(margin),float(b),float(C))
            margins.append((margin,i,p))
    print('half-turn and terminal tests: 126 peak brackets of 160 shells;',len(margins),'feasible cells; minimum gap',float(min(margins)[0]),'at',min(margins)[1:])
    print('sup sqrt(I) < 2.94 for 100/61 <= U <= 100/39')
if __name__=='__main__':prove()
