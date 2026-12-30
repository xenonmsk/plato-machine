"""Dyadic Fourier cross-check. No imports from the primary method.
After enumeration, compare the signed list and intersect all 63 point enclosures.
"""
import sys, json, hashlib, csv
from fractions import Fraction as Q
from pathlib import Path
from math import gcd,isqrt,ceil,comb

if not __debug__: raise RuntimeError('assertions required')
HERE=Path(__file__).resolve().parent
def atan(a):
    v=sum(Q((-1)**j,(2*j+1)*a**(2*j+1)) for j in range(48))
    return v,v+Q(1,97*a**97)
# pi/4=arctan(1/2)+arctan(1/3), both arguments positive, sum in first quadrant
l,h=atan(2);u,v=atan(3)
PL=4*(l+u);PU=4*(h+v)
assert 0<PU-PL<Q(1,10**29)
assert int(20000/PL)==int(20000/PU)==6366
def drange(p,n,S):
    a,b=0,S
    target=2*n*n*S**3
    while b-a>1:
        v=(a+b)//2
        if 3*p*p*v**3<=target:a=v
        else:b=v
    assert 3*p*p*a**3<=target<3*p*p*b**3
    return a,b

# Independent Fourier residual. The scalar real argument is q=|1+z|^2-1.
# Dyadic grid, rounding to nearest, crop after every product, pay omitted modes.
S=1<<132
J=24
class Ball:
    def __init__(self,c=None,rad=0):
        self.c={j:a for j,a in (c or {}).items() if a}
        self.r=rad
        assert isinstance(rad,int) and rad>=0
        self.norm=sum(abs(a) for a in self.c.values())
    def __add__(x,y):
        t=x.c.copy()
        for j,b in y.c.items():t[j]=t.get(j,0)+b
        return Ball(t,x.r+y.r)
    def __neg__(x):return Ball({j:-a for j,a in x.c.items()},x.r)
    def __sub__(x,y):return x+-y
    def conj(x):return Ball({-j:a for j,a in x.c.items()},x.r)
    def shift(x,k):return Ball({j+k:a for j,a in x.c.items()},x.r)
    def mulQ(x,t):
        t=Q(t)
        return Ball({j:round(v*t) for j,v in x.c.items()},ceil(abs(t)*x.r+Q(len(x.c),2)))
    def __mul__(x,y):
        t={}
        for i,a in x.c.items():
            for j,b in y.c.items():t[i+j]=t.get(i+j,0)+a*b
        error=x.r*(y.norm+y.r)+x.norm*y.r
        error+=sum(abs(v) for j,v in t.items() if abs(j)>J)
        vals={j:(v+S//2)//S for j,v in t.items() if abs(j)<=J}
        return Ball(vals,(error+S-1)//S+(len(vals)+1)//2)
    def even(x):return Ball({j:v for j,v in x.c.items() if j%2==0},x.r)
one=Ball({0:S});zero=Ball()
def radial(z,m):
    assert m in (1,3)
    q=z+z.conj()+z*z.conj()
    bound=Q(q.norm+q.r,S)
    assert bound<Q(1,50)
    y=term=one
    for i in range(1,21):
        term=term*q
        # (1+q)^(-1/2) and (1+q)^(-3/2) by central binomial coefficients
        y=y+term.mulQ(Q((-1)**i*comb(2*i,i)*(1 if m==1 else 2*i+1),4**i))
    # For both exponents the absolute coefficient <=2i+1.
    # Tail <= bound^21 (43/(1-bound)+2bound/(1-bound)^2) <45 bound^21.
    return Ball(y.c,y.r+ceil(45*S*bound**21))
def field(z):return (one+z)*radial(z,3)
def lin(z):return (z+z.conj().mulQ(3)).mulQ(Q(-1,2))
def solve(z,t,r):
    # Apply -L^{-1} times t^2, t=1 for the inner row and t=r for the outer.
    # Invert the 2x2 system by elimination. Radius uses ||inner|| <2, ||outer*r^2||<=1/3.
    z=z.even(); b=3*t*t/2
    vals={0:round(Q(z.c.get(0,0),3))}
    for j in range(2,J+1,2):
        a=(1-r)*j
        A=a*a+2*t*a+b;D=a*a-2*t*a+b
        v=z.c.get(j,0)*t*t;w=z.c.get(-j,0)*t*t
        left=(v-b*w/D)/(A-b*b/D)
        right=(w-b*left)/D
        vals[j]=round(left);vals[-j]=round(right)
    return Ball(vals,ceil(z.r*(2 if t==1 else Q(1,3))+Q(len(vals),2)))
def point(p,n):
    r=Q(n,p)
    assert 0<abs(r)<=Q(1,256)
    lo,hi=drange(p,n,S);d=Ball({0:lo},hi-lo)
    l,h=Q(lo,S),Q(hi,S)
    assert h<Q('.011')
    def iterate(u,w):
        b=(d*(one+u)).mulQ(Q(1,2)).shift(1)
        plus=field(w+b);minus=field(w-b)
        a=field(u)-one-lin(u)+((d*d)*(plus-minus)).shift(-1).mulQ(Q(1,2))
        b=(plus+minus).mulQ(Q(1,2))-one-lin(w)
        return solve(a,Q(1),r),solve(b,r,r)
    u=w=zero
    for i in range(8):
        a,b=iterate(u,w);u,w=Ball(a.c),Ball(b.c)
    ur=Q('1.23')*l**3;wr=Q('.0875')*l**2
    assert u.norm<S*ur and w.norm<S*wr
    a,b=iterate(u,w)
    eta=max(Q((a-u).norm+a.r,S)/ur,Q((b-w).norm+b.r,S)/wr)/Q('.89')
    u=Ball(u.c,ceil(eta*Q('1.23')*h**3*S))
    w=Ball(w.c,ceil(eta*Q('.0875')*h**2*S))
    b=(d*(one+u)).mulQ(Q(1,2)).shift(1)
    V=(radial(u,1)+d*(radial(w+b,1)+radial(w-b,1))).even()
    # No extremum-location assumption needed. The l1 sum bounds the entire oscillation.
    # A test at pi/2 provides the opposite one-sided inequality.
    mu=V.c[0]
    rest=sum(abs(v) for j,v in V.c.items() if j)
    low=sum(v*(-1 if j%4 else 1) for j,v in V.c.items())
    assert 0<mu-rest-V.r and 0<low-V.r and mu-V.r>low+V.r
    k_l=Q(mu-V.r,low+V.r)-1
    k_h=Q(rest+V.r,mu-rest-V.r)
    mean_l,mean_h=Q(mu-V.r,S),Q(mu+V.r,S)
    # Stronger secondary check of the exact extremum location of the centre.
    # k_l, k_h above remain the decision criterion, with no derivative test needed.
    assert all(V.c.get(-i)==a for i,a in V.c.items())
    assert 4*V.c[2]>sum(i*i*abs(v) for i,v in V.c.items() if i>2)
    peak=sum(V.c.values())
    near=V.r
    ll=max(Q(mu-near,low+near)-1,1-Q(mu+near,peak-near))
    hh=max(Q(mu+near,low-near)-1,1-Q(mu-near,peak+near))
    assert k_l<=ll<=hh<=k_h
    return k_l,k_h,(PL*p)**2*mean_l**3/4,(PU*p)**2*mean_h**3/4,eta,ll,hh


TH=Q(1,10**6)
def solve_all():
    # Independent enumeration, physical time squared. The exact d^3 is never rounded.
    inside=set();unknown=set();times={};oldin=set();oldun=set()
    qmax=int(20000/PL); grid=1<<94
    assert qmax==int(20000/PU)
    tested=0
    for m in range(1,qmax//256+1):
        for p in range(256*m,qmax+1):
            if gcd(m,p)>1:continue
            tested+=1
            l,h=drange(p,m,grid)
            dl,dh=Q(l,grid),Q(h,grid)
            d3=Q(2*m*m,3*p*p)
            assert dl**3<=d3<dh**3
            # Two-sided time window using M and M^3 instead of raw time.
            lo=1+2*dl+d3/12-Q('2.1')*d3*dh**2
            hi=1+2*dh+d3/12+Q('2.1')*d3*dh**2
            t0=(p*PL)**2*lo**3/4
            t1=(p*PU)**2*hi**3/4
            # Separate radial-envelope bound from the shooting supplement.
            crit_lo=Q(20000,p)/PU-8*d3
            crit_hi=Q(20000,p)/PL+8*d3
            old_yes=crit_lo>0 and crit_lo**2>=(1+2*dh)**3
            old_maybe=crit_hi>0 and crit_hi**2>=(1+2*dl)**3
            for n in [-m,m]:
                key=p,n;r=Q(n,p)
                center=Q(7,12)+Q(19,18)*r
                if old_yes and r**2*(center+4*dh**2)<=TH*(1+2*dl):
                    oldin.add(key)
                elif old_maybe and r**2*(center-4*dh**2)<=TH*(1+2*dh):
                    oldun.add(key)
                a=1-r; amp=Q(3,8)+Q(3,4)*(a+1)/(a*(4*a*a-1))
                e=Q(14,5)*dh**2
                assert amp>e
                sufficient=d3*(amp+e)/(lo-d3*(amp+e))
                necessary=d3*(amp-e)/(hi-d3*(amp-e))
                if t0>10000**2 or necessary>TH:continue
                times[p,m]=t0,t1
                if t1<=10000**2 and sufficient<=TH:inside.add(key)
                else:unknown.add(key)
    print('Coprime pairs, each tested at both signs:',tested)
    print('Analytic preliminary:',len(inside),'undecided',len(unknown))
    print('Earlier preliminary:',len(oldin),'undecided',len(oldun))
    certain=set(inside)
    # Decide boundary points independently of any integration data.
    pts={}
    for p,n in sorted(unknown):
        a,b,c,d,t,w,y=pts[p,n]=point(p,n)
        assert d<10000**2
        if b<=TH:inside.add((p,n))
        else: assert a>TH
    assert len(inside)==31144
    assert len(certain)==31139 and len(unknown)==12
    plus={(p,n) for p,n in inside if n>0}
    minus={(p,-n) for p,n in inside if n<0}
    assert plus<=minus and len(plus)==15552 and len(minus)==15592
    print('Included +, -, excess, labelled types:',len(plus),len(minus),len(minus-plus),len(inside)*3)
    out=sorted(inside)
    uid=hashlib.sha256(''.join(f'{p} {n}\n' for p,n in out).encode()).hexdigest()
    print('Sorted signed census SHA256:',uid)
    selected=[]
    for key in sorted(minus):
        t0,t1=times[key]
        assert t1<=10000**2
        lo=isqrt(t0.numerator*grid*grid//t0.denominator)
        hi=isqrt(t1.numerator*grid*grid//t1.denominator)+1
        assert (Q(lo,grid))**2<=t0<=t1<(Q(hi,grid))**2
        selected.append((lo,hi,key))
    selected.sort()
    gap,left,right=min((Q(b[0]-a[1],grid),a[2],b[2]) for a,b in zip(selected,selected[1:]))
    assert gap>Q('0.00019')
    print('Intergroup gap:',float(gap),left,right)
    g,pair=min((Q(4*n**5,22500*p**4)*PL,(p,n)) for p,n in plus)
    assert g>Q(3,10**19)
    print('Internal lower estimate:',float(g),pair)
    assert tested==48070
    with (HERE.parent/'data/periods.csv').open(newline='') as f:
        table={(int(d['p']),int(d['n'])) for d in csv.DictReader(f)}
    assert inside==table
    with (HERE.parent/'data/boundary.csv').open(newline='') as f:
        table={(int(d['p']),int(d['n'])) for d in csv.DictReader(f)}
    assert unknown==table
    if '--shooting' in sys.argv:
        sys.path.insert(0,str(HERE.parent/'shooting'))
        import boxes
        points={}
        for file in sorted((HERE.parent/'shooting/endpoints').glob('*_*.txt')):
            p,n=key=tuple(map(int,file.stem.split('_')))
            row=boxes.inspect(file.read_text(),(p,n,80,112))
            boxes.link(p,n,row)
            a,b,c,d,t,w,y=pts[key] if key in pts else point(p,n)
            k=row['thickness']
            z=row['period']
            assert w<=k.hi and k.lo<=y
            assert c<=z.hi**2 and z.lo**2<=d
            assert b<=TH if key in inside else a>TH
            assert k.hi<=TH if key in inside else k.lo>TH
            points[key]=k.hi<=TH
        assert len(points)==63 and unknown<=oldun<=points.keys()
        assert oldin|{key for key in oldun if points[key]}==inside
        print('Fourier and shooting enclosures overlap on 63 signed points.')
    print('Signed catalogue and all 12 threshold decisions reproduced.')

if __name__=='__main__':
    solve_all()
