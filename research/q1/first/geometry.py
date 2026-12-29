"""Conditional geometry of all eight matched flights, independently of the C++ jets.

All enclosures use Python integers on a uniform 2**-160 grid.  There is no
call to the packaged integrator, its intermediates or its output.  This
assumes a solution of the stated shooting equations in the numbered boxes.
It checks geometry and first returns, not existence or the narrow time bands.
Run with python3 -IB geometry.py (assertions must be enabled).
"""
from math import isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("enable assertions")
ROOT = Path(__file__).resolve().parents[1] / 'flights' / 'data'
P = 160
S = 1 << P


def grid(x):
    a, b = x.as_integer_ratio()
    assert (a*S) % b == 0
    return (a*S)//b


class Reject(Exception):
    pass


class B:
    __slots__ = 'l','r'

    def __init__(self, l, r):
        self.l, self.r = l, r
        assert l <= r

    def __add__(x, y):
        return B(x.l+y.l, x.r+y.r)

    def __sub__(x, y):
        return B(x.l-y.r, x.r-y.l)

    def __neg__(x):
        return B(-x.r, -x.l)

    def __mul__(x, y):
        a,b,c,d = x.l*y.l, x.l*y.r, x.r*y.l, x.r*y.r
        return B(min(a,b,c,d)>>P, -((-max(a,b,c,d))>>P))

    def rat(x, a, b=1):
        assert b > 0
        if a < 0:
            return (-x).rat(-a,b)
        return B(x.l*a//b, -((-x.r*a)//b))

    def sq(x):
        l2 = 0 if x.l <= 0 <= x.r else min(x.l*x.l, x.r*x.r)
        u2 = max(x.l*x.l, x.r*x.r)
        return B(l2>>P, -((-u2)>>P))

    def root(x):
        if x.l <= 0:
            raise Reject
        return B(isqrt(x.l*S), isqrt(x.r*S)+1)

    def recip(x):
        if x.l <= 0:
            raise Reject
        return B((S*S)//x.r, -((-S*S)//x.l))

    def hull(x,y):
        return B(min(x.l,y.l), max(x.r,y.r))

    def expand(x):
        m = (x.r-x.l)//6 + 256
        return B(x.l-m, x.r+m)

    def contains(x,y):
        return x.l < y.l and y.r < x.r

    def sign(x):
        return (x.l>0)-(x.r<0)


ONE = B(S,S)


def ball(x, r=0):
    a,b = grid(x), grid(r)
    assert b >= 0
    return B(a-b,a+b)


def dot(a,b):
    return a[0]*b[0]+a[1]*b[1]


def det(a,b):
    return a[0]*b[1]-a[1]*b[0]


def norm(a):
    return a[0].sq()+a[1].sq()


def add(a,b):
    return a[0]+b[0], a[1]+b[1]


def sub(a,b):
    return a[0]-b[0], a[1]-b[1]


def scale(a,t):
    return a[0]*t,a[1]*t


def rat(a,n,d=1):
    return a[0].rat(n,d), a[1].rat(n,d)


def complex_product(a,b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def separation(z):
    return z[0].sq()-z[1].sq(), (z[0]*z[1]).rat(2)


def split(q):
    return q[:2], q[2:4], q[4:6], q[6:]


def field(q, second=False):
    z,w,u,v=split(q)
    b=norm(z)
    half=rat(separation(z),1,2)
    L,R=sub(u,half),add(u,half)
    il,ir=norm(L).root().recip(),norm(R).root().recip()
    jl,jr=il.sq()*il,ir.sq()*ir
    A,C=scale(L,jl),scale(R,jr)
    g=il+ir-ONE-norm(v).rat(1,3)
    a=add(A,C)
    zd=(z[0],-z[1])
    H=complex_product(zd,sub(A,C))
    wp=add(scale(z,g),scale(H,b.rat(1,2)))
    up=scale(v,b)
    vp=scale(a,b.rat(-3,2))
    if not second:
        return tuple(w)+wp+up+vp
    # Explicit accelerations, independent of a series recurrence.
    bp=dot(z,w).rat(2)
    qh=complex_product(z,w)
    Lp,Rp=sub(up,qh),add(up,qh)
    al,ar=dot(L,Lp)*jl,dot(R,Rp)*jr
    Ap=sub(scale(Lp,jl),scale(L,(al*il.sq()).rat(3)))
    Cp=sub(scale(Rp,jr),scale(R,(ar*ir.sq()).rat(3)))
    gp=-al-ar-dot(v,vp).rat(2,3)
    wd=w[0],-w[1]
    Hp=add(complex_product(wd,sub(A,C)),complex_product(zd,sub(Ap,Cp)))
    wpp=add(add(scale(w,g),scale(z,gp)),
            rat(add(scale(Hp,b),scale(H,bp)),1,2))
    upp=add(scale(v,bp),scale(vp,b))
    vpp=rat(add(scale(a,bp),scale(add(Ap,Cp),b)),-3,2)
    return wp+wpp+upp+vpp


def substep(q,h):
    # Continuation by the integral equation. No 21-term Taylor jets.
    dt=B(0,h.r)
    rhs0=field(q)
    box=[(x+dt*f).expand() for x,f in zip(q,rhs0)]
    for trial in range(9):
        rhs=field(box)
        image=[x+dt*f for x,f in zip(q,rhs)]
        if all(x.contains(y) for x,y in zip(box,image)):
            return box,rhs0
        box=[x if x.contains(y) else x.hull(y).expand() for x,y in zip(box,image)]
    raise Reject


def event_info(q):
    z,w,u,v=split(q)
    b=norm(z)
    r=separation(z)
    d=min(b.l,norm(sub(u,rat(r,1,2))).root().l,norm(add(u,rat(r,1,2))).root().l)
    K=norm(w)*b.recip()+norm(v).rat(1,3)
    return d,K,det(r,u).sign()


def crossing(q,i,actual):
    z,w,u,v=split(q)
    r=separation(z)
    ds=(det(complex_product(z,w),u).rat(2)+norm(z)*det(r,v)).sign()
    if not ds:
        raise Reject
    if not actual:
        return ds,None
    # At a collinearity the body opposite the longest pair is in the middle.
    # Compare *squared distances*, independent of projection thresholds.
    left=norm(sub(u,rat(r,1,2)))
    right=norm(add(u,rat(r,1,2)))
    pair=norm(z).sq()
    dist=[None]*3
    dist[i],dist[(i+1)%3],dist[(i+2)%3]=pair,right,left
    winner=[j for j in range(3) if all(k==j or dist[j].l>dist[k].r for k in range(3))]
    if len(winner)!=1:
        raise Reject
    return ds,winner[0]+1


def segment(q,h,i,first,last,slow,n):
    dt=h.rat(1,n)
    assert dt.l > 0
    second=dt.sq().rat(1,2)
    dmin,kmin,kmax=100*S,100000*S,0
    uncertain=set()
    # These sums are only coarse flight-time bounds.
    time=B(0,0)
    for k in range(n):
        box,rhs=substep(q,dt)
        d,K,sign=event_info(box)
        if d*10**9 <= S*54822:
            raise Reject
        if slow and K.r*2 >= S:
            raise Reject
        if not slow and K.l*2000000 <= 3*S:
            raise Reject
        dmin,kmin,kmax=min(dmin,d),min(kmin,K.l),max(kmax,K.r)
        time=time+dt*norm(box[:2])
        if not sign:
            uncertain.add(crossing(box,i,first!=last))
        if k+1 < n:
            dd=field(box,True)
            q=[x+dt*y+second*z for x,y,z in zip(q,rhs,dd)]
    if len(uncertain)>1:
        raise Reject
    # A C1 real function with all possible zeros simple and with the
    # same derivative sign has at most one zero on this compact segment.
    if first!=last:
        if not uncertain:
            raise Reject
        direction,label=next(iter(uncertain))
        if direction!=last or label is None:
            raise Reject
    else:
        label=None
    return dmin,kmin,kmax,label,time


def node(row):
    return [ball(x,y) for x,y in zip(row[2:10],row[10:])]


def audit(path):
    t=path.read_text(encoding='ascii').split()
    assert len(t)==2236
    a=list(map(float,t[12:]))
    nodes=[a[18*i:18*(i+1)] for i in range(123)]
    delta=ball(a[-8],a[-3])
    boxes=[node(row) for row in nodes]
    events=[event_info(q) for q in boxes]
    assert all(e[2] for e in events)
    for edge in (0,-1):
        assert events[edge][1].r*2*10**6 < S
        assert events[edge][0]*5>7*S
    labels=[]
    dmin,kh,kl=100*S,0,100000*S
    divisions=[]
    time=B(0,0)
    for j in range(122):
        h=ball(nodes[j][1])
        if j==121:
            h=h+delta
        slow=j in (0,121)
        for n in (1,2,4,8,16,32,64,128):
            try:
                d,k0,k1,m,clock=segment(boxes[j],h,int(nodes[j][0]),
                                         events[j][2],events[j+1][2],slow,n)
                break
            except Reject:
                pass
        else:
            raise RuntimeError(f"{path.name} segment {j} unresolved")
        divisions.append(n)
        dmin=min(dmin,d)
        if slow:
            kh=max(kh,k1)
        else:
            kl=min(kl,k0)
        if m:
            labels.append((j,m))
        time=time+clock
    word=''.join(str(m) for _,m in labels)
    expected=('3232132','3231231')[int(path.stem[3])]
    assert word==expected
    assert 6*S<time.l<=time.r<13*S
    return (dmin,kh,kl,labels,divisions,time)


def main():
    print('Exact fixed-point geometry, P =',P)
    print('Conditional on the shooting zeros. Time ranges are deliberately coarse.')
    files=sorted(ROOT.glob('arc???.dat'))
    assert len(files)==8
    for f in files:
        d,kh,kl,events,n,t=audit(f)
        print(f.stem,'crossings on zero-based segments',events)
        print('  clearance >', (d*10**12-1)//S, '/ 10^12',
              'slow K <',kh*10000//S+1,'/ 10000',
              'fast K >',(kl*10000-1)//S,'/ 10000')
        print('  clock in',((t.l*1000-1)//S,t.r*1000//S+1),'/1000',
              'accepted tubes',sum(n),'max subdivisions',max(n))
    print('All 976 segments passed collision, marker and syzygy checks.')


if __name__=='__main__':
    main()
