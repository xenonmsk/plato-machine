"""Independent exact check for the diameter argument at kappa = 501/1000.
All flows are hypothetical, the proof alternatives operate on closed boxes.
Use Python 3.11+ with assertions.
"""
from fractions import Fraction as Q
from math import isqrt
from collections import Counter
if not __debug__: raise RuntimeError('Assertions required')
F=10**14
def lower(z):return Q(z.numerator*F//z.denominator,F)
def upper(z):return -lower(-z)
def rt(z):return Q(isqrt(z.numerator*F*F//z.denominator),F)
def root(z):return rt(z)+Q(1,F)
R=Q(11,5)
A=Q(6,5)
B=A*A/4
L=Q(2000,1501)
H=Q(2000,499)
h=1/H
J=9*A/16
xy=Q(7,2)
yy=Q(301,100)
v=Q(1573,1000)
C=Q(11,100)
c=Q(1,2)
d=Q(31,100)
S=2/R-B/R**3-J/(3*R**2)-Q(2,500)
slope=4*R/3
h2=h*h
Imin=9*h2
R2=R*R
def constants():
    assert 4*(H-1)<xy**2 and 3*(H-1)<yy**2
    assert 2/(501-3/L)<Q(1,6) and 501-A/2>500
    assert A/(2*R)<Q(3,10) and 3*R**2>J*R+9*B/2
    assert 1+S-2*R/(R**2-B)>Q(5,6)
    assert 3*S>v*v
    assert (500-R)/yy>(A-h)/c
    assert 1/d+2/R-B/R**3>H
    assert 2*R2/3+d*d/2-Imin>H-2
    assert R/(R2-B)**2<C
    assert 8*C*2*A**3<4
    print('strict speed square margin',3*S-v*v)
# Squared separation x and inward momentum u. Round enclosing values only.
# Integrate the exact linear weight for each shortfall rectangle instead of
# the minimum kernel. Keep a second lower bound on R obtained from the speed.
def cover(x,y,u,U,N):
    a=rt(x);b=root(y)
    m=2*root((H-2)*(y/2+2*R2/3-Imin))
    need=U+m-slope*v
    if need<0:return 'slope'
    velo=upper((U+m)/slope)
    eb=2*R/(R2-y/4)-1-v*v/3
    assert eb<0
    ang=(4*b+4*x*eb-max(0,u,-U)**2)/(1+3*x/(4*R2))
    if ang<0:return 'spin'
    if u>c*b:
        # Speed barrier with y0 bounded in squared coordinates.
        tam=root(ang)+C*(b**3-h**3)/(2*c)
        diff=u*u/y+4/h-4/a-tam*tam*(1/h2-1/y)-2*C*(y-h2)
        if diff>c*c:return 'fall'
    el=lower(2/root(R2+y/4)-1-velo*velo/3-3*ang/(16*R2))
    eh=upper(eb)
    X,Y=x,y
    D,E=2*u,2*U
    r=R
    dt=Q(1,N)
    dq=dt**2/2
    for i in range(N):
        # lower envelope from the independent radial and total speed estimates
        z=r-yy*dt
        j=max(h,rt(X)-xy*dt)
        k=root(Y)+xy*dt
        if z-k/2<=Q(2,5):break
        den=z*z-k*k/4
        gap=lower(H-1/j-2*z/den)
        if gap>0:
            need-=gap*Q(2*N-2*i-1,N*N)
            if need<0:return 'integral'
        tide=upper(z/den**2)
        grow=upper(xy*k*tide*dt)
        el-=grow
        eh+=grow
        low=lower(max(-4/j,8*el+4/k)-2*k*k*tide)
        high=upper(min(8*(H-1)-4/k,8*eh+4/j)+4*k*k*tide)
        # no credit for a spurious empty propagated interval
        if low>high: break
        X=max(h2,lower(X+D*dt+low*dq))
        Y=upper(Y+E*dt+high*dq)
        if X>Y: break
        D=lower(D+dt*low)
        E=upper(E+dt*high)
        gravity=upper(3*(z*z+k*k/4)/den**2)
        r=max(z,lower(r-velo*dt-gravity*dq))
        velo=min(yy,upper(velo+gravity*dt))
    return None

def run(depth=26):
    constants()
    from hashlib import sha256
    hsh=sha256()
    todo=[(d*d,A*A,-Q(11,10),Q(11,10),0)]
    assert Q(11,10)**2>A
    depthmax=0
    count=Counter()
    area=Q(0)
    while todo:
        x,y,u,U,level=todo.pop()
        res=cover(x,y,u,U,64 if level<12 else 144 if level<17 else 288)
        if res:
            count[res]+=1
            area+=(y-x)*(U-u)
            hsh.update(str((x,y,u,U,res)).encode())
            depthmax=max(depthmax,level)
        else:
            assert level<depth,(x,y,u,U)
            if 2*(y-x)>U-u:
                t=(x+y)/2
                todo.extend([(x,t,u,U,level+1),(t,y,u,U,level+1)])
            else:
                t=(u+U)/2
                todo.extend([(x,y,u,t,level+1),(x,y,t,U,level+1)])
    assert area==(A*A-d*d)*Q(11,5)
    print('counts',sorted(count.items()),'leaves',sum(count.values()),'depth',depthmax)
    print('area',area,'digest',hsh.hexdigest())
if __name__=='__main__':run()
