"""Independent arithmetic on the terminal enclosures in Dubiel, Result XXXVII.
Usage in README.md
An already parsed integer table with the identical digest can be read from '-'.
No network or integration. The continuous bounds are external inputs.
"""
from fractions import Fraction as Q
import hashlib
import runpy
from itertools import combinations, product
from math import isqrt
from pathlib import Path
import re
import sys

if not __debug__ or not sys.flags.isolated or len(sys.argv)!=2:
    raise SystemExit(__doc__)


def inputs(root):
    if root=='-':
        values = [list(map(int,l.split())) for l in sys.stdin.read().splitlines()]
    else:
        bound = {
            'Dep2.v':'61f4d2b47474be112791f3e97b567c9f505dde45013f594da535fcc030b6b50b',
            'Dirs4.v':'2e11d1139d582fcc993f2237b2e2d0462391903e00019fde07ed428a6757ef25',
            'Etats4.v':'5d16597ad5f685a34df0b12c35159ff1d59598d02fc387912a2ab86210c7264a',
            'Fin3.v':'382292dfac01f7eb472e887311c5c213ae708ddd7d2a072e62c262a67414aa17'
        }
        def nums(name,start,end):
            raw = (Path(root)/name).read_bytes()
            assert hashlib.sha256(raw).hexdigest() == bound[name], name
            s = raw.decode('utf-8').split(start)[1].split(end)[0]
            return list(map(int,re.findall(r'-?[0-9]+',s)))
        values = [nums('Dep2.v','Definition dep : list BigZ.t := [','].'),
                  nums('Etats4.v','Definition etat_16 := prepare [','.'),
                  nums('Dirs4.v','Definition L_16 := suite [','].'),
                  nums('Fin3.v','Definition M0 : list (list Z) :=',']]%Z'),
                  nums('Fin3.v','Definition dirs : list (list Z) :=',']]%Z'),
                  nums('Etats4.v','Definition etat_4 := prepare [','.'),
                  nums('Dep2.v','Definition lpas : list BigZ.t := [','].')]
    assert list(map(len,values))==[8,75,680,16,80,75,496]
    sig = hashlib.sha256('\n'.join(' '.join(map(str,row)) for row in values).encode()).hexdigest()
    assert sig=='fb0f082c9fbd8e5e76f0b43607ad446fd21cdeb5a2a9f35bbfe71238f63c61d0'
    print('Bound public integer table',sig)
    return values


def floor_div(n,d):
    assert d>0
    return n//d


def up(n,d):
    return -floor_div(-n,d)


D = 1<<416


class B:
    """Interval [l,h]/D on a single dyadic grid."""
    __slots__ = ('l','h')
    def __init__(self,l,h=None):
        if h is None:
            assert isinstance(l,int)
            self.l=self.h=l*D
        else:
            assert isinstance(l,int) and isinstance(h,int) and l<=h
            self.l,self.h=l,h

    def __add__(x,y):
        if isinstance(y,int):
            y=B(y)
        if not isinstance(y,B):
            return NotImplemented
        return B(x.l+y.l,x.h+y.h)
    __radd__=__add__

    def __neg__(x):
        return B(-x.h,-x.l)

    def __sub__(x,y):
        return x+(-y)

    def __rsub__(x,y):
        return y+(-x)

    def __mul__(x,y):
        if isinstance(y,int):
            return B(min(y*x.l,y*x.h),max(y*x.l,y*x.h))
        if not isinstance(y,B):
            return NotImplemented
        p=(x.l*y.l,x.l*y.h,x.h*y.l,x.h*y.h)
        return B(min(p)//D,up(max(p),D))
    __rmul__=__mul__

    def inv(x):
        if x.h<0:
            return -(-x).inv()
        assert x.l>0
        return B(D**2//x.h,up(D**2,x.l))

    def __truediv__(x,y):
        return x*(B(y) if isinstance(y,int) else y).inv()

    def sqrt(x):
        assert x.l>0
        return B(isqrt(x.l*D),isqrt(x.h*D)+1)

    def pow(x,num,den):
        while den>1:
            assert den%2==0
            x=x.sqrt()
            den//=2
        if num<0:
            x=x.inv()
        z=B(1)
        for _ in range(abs(num)):
            z=z*x
        return z

    def wide(x,r):
        assert r>=0
        return B(x.l-r,x.h+r)

    def str(x,places=18):
        t=10**places
        return '['+str(x.l*t//D)+','+str(up(x.h*t,D))+'] / 10^'+str(places)
    __repr__=str


Z=B(0)


class J:
    """Ordinary Taylor coefficients through order three."""
    def __init__(self,*v):
        self.v=tuple(v)+(Z,)*(4-len(v))
        assert len(self.v)==4 and all(isinstance(t,B) for t in self.v)

    def __getitem__(self,k):
        return self.v[k]

    def __add__(x,y):
        return J(*(a+b for a,b in zip(x.v,y.v)))

    def __neg__(x):
        return J(*(-v for v in x.v))

    def __sub__(x,y):
        return x+(-y)

    def __mul__(x,y):
        if isinstance(y,(int,B)):
            return J(*(a*y for a in x.v))
        return J(*(sum(x[i]*y[n-i] for i in range(n+1)) for n in range(4)))
    __rmul__=__mul__

    def pow(x,num,den):
        w=J(Z,*x.v[1:])*x[0].inv()
        a=b=J(B(1))
        for k in range(1,4):
            b=b*w*(B(num-(k-1)*den)/(k*den))
            a=a+b
        return a*x[0].pow(num,den)


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),Z if isinstance(a[0],B) else J())


def mm(A,C):
    return [[dot(row,col) for col in zip(*C)] for row in A]


def inv2(A):
    (a,b),(c,d)=A
    h=(a*d-b*c).inv()
    return [[d*h,-b*h],[-c*h,a*h]]


def field(q,w=None):
    """The acceleration or its derivative in the direction w."""
    def force(x,v):
        z=dot(x,x)
        if w is None:
            return [a*z.pow(-3,2) for a in x]
        return [b*z.pow(-3,2)-3*dot(x,v)*a*z.pow(-5,2) for a,b in zip(x,v)]
    v=[J()]*4 if w is None else w
    a=force(q[:2],v[:2])
    b=force(q[2:],v[2:])
    c=force([q[0]+q[2],q[1]+q[3]],[v[0]+v[2],v[1]+v[3]])
    return [12*(y-z)-23*x for x,y,z in zip(a,b,c)]+[15*(x-z)-20*y for x,y,z in zip(a,b,c)]


def event(state):
    q,v=state[:4],state[4:]
    a=field(q)
    j=field(q,v)
    k=field(q,a)
    # The base velocity vanishes, so the position jerk and D^2 a[v,v]
    # contribute only above degree three when multiplied by the time shift cubed.
    def flow(t):
        t2=t*t*B(2).inv()
        t3=t2*t*B(3).inv()
        x=[q[i]+t*v[i]+t2*a[i] for i in range(4)]
        u=[v[i]+t*a[i]+t2*j[i]+t3*k[i] for i in range(4)]
        return x,u,dot(x[2:],u[2:])
    if not hasattr(event,'raw'):
        event.raw=[]
    event.raw.append(dot(q[2:],v[2:])[1])
    rate=dot(q[2:],a[2:])[0]
    assert rate.l>0
    delta=[Z]*4
    for degree in range(1,4):
        delta[degree]=-flow(J(*delta))[2][degree]/rate
    x,u,res=flow(J(*delta))
    assert all(t.l<=0<=t.h for t in res.v)
    s=dot(x[2:],x[2:])
    def chart(a,pow_num,pow_den):
        f=-s.pow(pow_num,pow_den)
        return [(a[0]*x[2]+a[1]*x[3])*f,(a[1]*x[2]-a[0]*x[3])*f]
    return chart(x,-1,1)+chart(u,-1,4)


def least_test(A,S,cut,dt):
    # At a repeated period, every mark of time j*P/n is a brake.
    assert sum(dt[:124])==78571728099530 and sum(dt)==195220621139600
    P=Q(31*sum(dt),2**53)
    t=Q(31*sum(dt[:124]),2**53)
    assert Q('.671')<P<Q('.672') and Q('.270')<t<Q('.271')
    gap=Q('.048')
    assert P/14<gap and abs(t-P/3)<gap and abs(t-2*P/5)<gap
    def box(row,initial):
        if initial:
            rad=2**70
        else:
            norm=max(sum(abs(n) for n in row[i:i+8]) for i in range(8,72,8))
            assert 0<row[-2]<2**71
            rad=up(2*norm*row[-2],1<<400)
        return [B((v-rad)*(D>>400),(v+rad)*(D>>400)) for v in row[:4]]
    lower=list(map(Q,['.70','.99','1.66']))
    stay=list(map(Q,['.4','.65','1.3']))
    for pos in (box(A,True),box(S,False)):
        r,s=pos[:2],pos[2:]
        for d,y in zip(lower,[r,s,[r[0]+s[0],r[1]+s[1]]]):
            assert dot(y,y).l > D*d*d
    # A scale- and reflection-invariant labelled shape test.
    r,s=box(A,True)[:2],box(A,True)[2:]
    assert dot(r,r).l*100 > 54*dot(s,s).h
    r,s=box(S,False)[:2],box(S,False)[2:]
    assert dot(r,r).h*100 < 47*dot(s,s).l
    print("Distinct opposite shapes. Squared side ratios above .54 and below .47.")
    x=box(cut,False)[2:4]
    assert dot(x,x).h < D*Q('.04')**2
    for d,lo,masses in zip(stay,lower,((23,12,12),(15,20,15),(8,8,27))):
        acc=sum(v/r**2 for v,r in zip(masses,stay))
        assert lo-acc*gap**2/2>d
    print('Least labelled period',2*P,'at the public physical scale')
    print('Fourth cut at time',t,'with distance 12 < 0.04 excludes every odd repeat >=3.')


def state_jets(A,S,V,M,R):
    P=1<<400
    assert D%P==0
    unit=D//P
    frame=[S[8+8*i:16+8*i] for i in range(8)]
    assert max(abs(x) for row in frame for x in row) < 28*P
    nrm=max(sum(abs(x) for x in row) for row in frame)
    # Integer test on the unrounded inverse candidate (denominator 350*P).
    metric=[[25,15],[15,23]]
    inverse=[[23,-15],[-15,25]]
    def inverse_num(i,j):
        off_r,off_c=4*(1-j//4),4*(1-i//4)
        x,y=i%4//2,j%4//2
        sg=1 if i//4==j//4 else -1
        return sg*sum(inverse[x][k]*metric[l][y]*frame[off_r+2*l+j%2][off_c+2*k+i%2]
                      for k,l in product(range(2),repeat=2))
    C=[[inverse_num(i,j) for j in range(8)] for i in range(8)]
    invnorm=max(sum(abs(t) for t in row) for row in C)
    residue=max(sum(abs(sum(frame[i][k]*C[k][j] for k in range(8))
                        -int(i==j)*350*P**2) for j in range(8)) for i in range(8))
    assert nrm<80*P and invnorm<80*350*P and residue*2**290<350*P**2
    # In infinity norm each of the two rounded Newton steps has
    # ||I-B*C_new||<=err^2 + 80*8*(Cnorm+1)/P. Use integer grid units.
    err=(P>>290)+80*8
    cn=81
    for _ in range(2):
        rn=8*(cn+1)
        cn_next=up(cn*(P+err)+rn,P)
        err=up(err*err,P)+80*rn
        cn=cn_next
    ce=err+24
    assert 0<S[-1]<P and 0<S[-2]<2**71
    rd=4*(ce*nrm//P+1)+(nrm*S[-1]//P+1)
    assert rd*2**250 < P
    print('Frame residual < 2^-290 before rounding. Derivative error < 2^-250.')
    A0=[B((v-2**70)*unit,(v+2**70)*unit) for v in A]
    S0=[B((v-2**80)*unit,(v+2**80)*unit) for v in S[:4]]+[Z]*4
    assert all(abs(v)<2**80 for v in S[4:8])
    assert A[3]==0
    for state,intervals in [(A0,[(-714,-713),(-196,-195),(-1001,-999)]),
                            (S0,[(-680,-679),(-215,-214),(-1037,-1036),(-158,-157)])]:
        for x,(l,h) in zip(state,intervals):
            assert l*D<1000*x.l<=1000*x.h<h*D
    F=[[B(x*unit,x*unit) for x in row] for row in frame]
    U=[[x.wide(rd*unit) for x in row] for row in F]
    a,b,c=A0[:3]
    records=[]
    for i in range(20):
        d=R[4*i:4*i+4]
        h,k,l,m=[B(sum(x*y for x,y in zip(M[4*j:4*j+4],d)))/2**50 for j in range(4)]
        inp=[h,k,Z,Z,(15*a+23*c)*l,(15*a+23*c)*m,Z,25*b*l-(25*a+15*c)*m]
        first=[dot(row,inp) for row in U]
        def higher(v):
            assert len(v)==17 and all(e>=0 for e in v[1::2]) and v[16]>=0
            iv=[B((a-e)*unit,(a+e)*unit) for a,e in zip(v[:16:2],v[1:16:2])]
            rad=up(rd*v[16]*unit,P)
            return [dot(row,iv).wide(rad) for row in F]
        sec=higher(V[34*i:34*i+17])
        third=higher(V[34*i+17:34*i+34])
        out=event([J(*r) for r in zip(S0,first,sec,third)])
        records.append(out)
    assert len(event.raw)==20 and any(t.l>0 or t.h<0 for t in event.raw)
    print('Negative control rejected the uncorrected flight by a nonzero first event coefficient.')
    print('All 20 jets meet the stationary-distance event through cubic order.')
    return records, U


class Complex:
    def __init__(self,x=Z,y=Z):
        self.x=x
        self.y=y

    def __mul__(a,b):
        if isinstance(b,(int,B)):
            return Complex(a.x*b,a.y*b)
        return Complex(a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x)
    __rmul__=__mul__

    def __add__(a,b):
        return Complex(a.x+b.x,a.y+b.y)

    def conj(a):
        return Complex(a.x,-a.y)


def recover(v,rays):
    a=range(4)
    V=[v[i] for i in a]
    R=[tuple(rays[i:i+4]) for i in range(0,len(rays),4)]
    def key(*nums):
        return tuple(sorted(nums))
    def direction(*idx):
        w=[0]*4
        for i in idx:
            w[abs(i)-1]=1 if i>0 else -1
        return v[R.index(tuple(w))]
    second=[]
    third=[]
    for j in a:
        p={(i,i):V[i][j][2] for i in a}
        r={(i,i,i):V[i][j][3] for i in a}
        for u,w in combinations(a,2):
            h=direction(u+1,w+1)[j]
            g=direction(u+1,-w-1)[j]
            p[u,w]=h[2]-V[u][j][2]-V[w][j][2]
            r[u,u,w]=(h[3]-g[3])/2-V[w][j][3]
            r[u,w,w]=(h[3]+g[3])/2-V[u][j][3]
        for u,w,t in combinations(a,3):
            h=direction(u+1,w+1,t+1)[j]
            r[u,w,t]=h[3]-sum(x for m,x in r.items() if set(m)<={u,w,t})
        for row,d in enumerate(R):
            for deg,poly in ((2,p),(3,r)):
                val=Z
                for m,x in poly.items():
                    y=x
                    for i in m:
                        y=y*d[i]
                    val=val+y
                diff=val-v[row][j][deg]
                assert diff.l<=0<=diff.h
        second.append(p)
        third.append(r)
    return [[V[i][j][1] for i in a] for j in a],second,third


def block_normal(A):
    def block(i,j):
        return [r[j:j+2] for r in A[i:i+2]]
    def diag(a,b):
        return [[a,Z],[Z,b]]
    a,b,c,d=block(0,0),block(0,2),block(2,0),block(2,2)
    g=[[-v for v in row] for row in mm(mm(inv2(a),b),mm(inv2(d),c))]
    (x,y),(z,w)=g
    root=((x-w)*(x-w)+4*y*z).sqrt()
    L=[(x+w+root)/2,(x+w-root)/2]
    h,k=[v.sqrt() for v in L]
    p,q=[(1+v).sqrt().inv() for v in L]
    U=[[L[0]-w,y],[z,L[1]-x]]
    W=mm(mm(inv2(d),mm(c,U)),diag(h.inv(),k.inv()))
    Up=mm(diag(p,q),inv2(mm(a,U)))
    Wp=mm(diag(h*p,k*q),inv2(mm(c,U)))
    sig=[Complex(p,h*p),Complex(q,k*q)]
    lam=sig+[s.conj() for s in sig]
    change=[[Complex(U[i][j%2]/2) for j in range(4)] for i in range(2)]
    change+=[[Complex(Z,W[i][j%2]*(1 if j>=2 else -1)/2) for j in range(4)] for i in range(2)]
    out=[[Complex(Up[j][i]) for i in range(2)]+[Complex(Z,Wp[j][i]) for i in range(2)] for j in range(2)]
    for i,j in product(range(2),range(4)):
        test=sum((out[i][k]*A[k][l]*change[l][j] for k,l in product(range(4),repeat=2)),Complex())
        xx=test.x-(lam[i].x if i==j else Z)
        yy=test.y-(lam[i].y if i==j else Z)
        assert xx.l<=0<=xx.h and yy.l<=0<=yy.h
    return change,out,lam,[2*(1-t)/(1+t) for t in L]


def transformed(P,W,O):
    out=[{},{}]
    for i,poly in enumerate(P):
        for mono,coeff in poly.items():
            for word in product(range(4),repeat=len(mono)):
                x=Complex(coeff)
                for u,v in zip(mono,word):
                    x=x*W[u][v]
                m=tuple(sorted(word))
                for j in range(2):
                    out[j][m]=out[j].get(m,Complex())+O[j][i]*x
    return out


def signs(W,twist,raw):
    p,_,_,mix,_=raw
    state=[B((n-2**70)*(D>>400),(n+2**70)*(D>>400)) for n in p[:3]]+[Z]
    x,y,z,_=state
    r,s=state[:2],state[2:]
    rs=[x+z,y]
    e=120*dot(r,r).pow(-1,2)+96*dot(s,s).pow(-1,2)+180*dot(rs,rs).pow(-1,2)
    S=[[B(t)/2**50 for t in mix[i:i+4]] for i in range(0,16,4)]
    pairs=[]
    for i in range(2):
        # z_i=1 gives position variation U e_i. z_i=i gives velocity W e_i.
        pos=[2*W[j][i].x for j in range(2)]
        vel=[-2*W[j][i].y for j in (2,3)]
        h,k,l,m=[dot(row,pos+vel) for row in S]
        dU=-120*dot(r,[h,k])*dot(r,r).pow(-3,2)-180*dot(rs,[h,k])*dot(rs,rs).pow(-3,2)
        dq=[w+t*dU/e for w,t in zip([h,k,Z,Z],state)]
        dv=[(15*x+23*z)*l,(15*x+23*z)*m,Z,25*y*l-(25*x+15*z)*m]
        momentum=[(25*dv[j]+15*dv[j+2])*12/35 for j in (0,1)]
        momentum+=[(15*dv[j]+23*dv[j+2])*12/35 for j in (0,1)]
        pairs.append((dq,momentum))
    for i,j in [(0,1),(1,0)]:
        w=dot(pairs[i][0],pairs[j][1])
        assert w.l<=0<=w.h
    factors=[dot(q,momentum)/2 for q,momentum in pairs]
    for i,v in enumerate(factors):
        print('Signed action coefficient',i+1,v.str(30))
    T=[[2*twist[i][j]/factors[j] for j in range(2)] for i in range(2)]
    diff=T[0][1]-T[1][0]
    assert diff.l<=0<=diff.h
    for i in range(2):
        for j in range(2):
            print('Full twist',i+1,j+1,T[i][j].str(8))
    det=T[0][0]*T[1][1]-T[0][1]*T[1][0]
    assert det.l>0
    assert factors[0].h<0<factors[1].l and T[0][0].l>0
    print('Positive determinant',det.str(3))
    return T


def direct_full(q,c,lam,R):
    """Solve (R P R) F = P by degrees, then normalize F itself."""
    one=Complex(B(1))
    L=[z*z for z in lam]
    def phase(m):
        v=one
        for i in m:
            v=v*L[i]
        return v
    def all_components(rows):
        return rows+[{tuple(sorted((i+2)%4 for i in m)):x.conj() for m,x in row.items()}
                     for row in rows]
    def quotient(x,y):
        return x*y.conj()*(y.x*y.x+y.y*y.y).inv()
    def plus_derivative(answers,polys,base,variation,conjugate=False,sign=1):
        for j,row in enumerate(polys):
            for (u,w),raw in row.items():
                coef=(raw.conj() if conjugate else raw)*sign
                for i,k in ((u,w),(w,u)):
                    for mon,v in variation[i].items():
                        key=tuple(sorted((k,*mon)))
                        answers[j][key]=answers[j][key]+coef*base[k]*v
    P2=all_components(q)
    F2=[{m:lam[j]*(v+v.conj()*phase(m)*(-1)) for m,v in row.items()}
        for j,row in enumerate(P2)]
    F3=[{m:v+v.conj()*phase(m)*(-1) for m,v in row.items()} for row in c]
    plus_derivative(F3,q,L,F2,conjugate=True,sign=-1)
    F3=[{m:lam[j]*v for m,v in row.items()} for j,row in enumerate(F3)]
    H2=[{m:quotient(v,phase(m)+L[j]*(-1)) for m,v in row.items()}
        for j,row in enumerate(F2)]
    plus_derivative(F3,F2[:2],[one]*4,H2)
    for j,k in product(range(2),repeat=2):
        m=tuple(sorted((j,k,k+2)))
        value=L[j].conj()*F3[j][m]
        for res in (value.x,value.y-2*R[j][k]):
            assert res.l<=0<=res.h and max(abs(res.l),abs(res.h))*10**28<D
    print('Direct full-return normalization agrees with doubled half coefficients within 10^-28.')


def twist(A,Q2,Q3,raw,gauge=(1,1)):
    W,O,lam,indices=block_normal(A)
    W=[[w*gauge[j%2] for j,w in enumerate(row)] for row in W]
    O=[[w*B(gauge[j]).inv() for w in row] for j,row in enumerate(O)]
    for i,v in enumerate(indices):
        print('Full reciprocal index',i+1,v.str(30))
    q=transformed(Q2,W,O)
    c=transformed(Q3,W,O)
    c0=[dict(row) for row in c]
    H=[{},{}]
    # Input-side quadratic correction for the half-map. The output-side
    # change enters as a direct, not truncated inverse, parametrization.
    for j in range(2):
        for m,v in q[j].items():
            a,b=m
            f=lam[j].conj()*v
            phase=lam[j].conj()*lam[a]*lam[b]
            H[j][m]=phase.x*(f.y/phase.y)-f.x
    H += [{tuple(sorted((a+2)%4 for a in m)):x for m,x in h.items()} for h in H]
    R=[[Z,Z],[Z,Z]]
    for j in range(2):
        # Q3 + D Q2 times H, as ordinary commuting monomials.
        for (u,w),coef in q[j].items():
            for i,k in ((u,w),(w,u)):
                for mon,v in H[i].items():
                    m=tuple(sorted((k,*mon)))
                    c[j][m]=c[j][m]+coef*v
        for k in range(2):
            m=tuple(sorted((j,k,k+2)))
            R[j][k]=(lam[j].conj()*c[j][m]).y
            print('Half-map b',j+1,k+1,R[j][k].str(30))
    direct_full(q,c0,lam,R)
    ratio=(R[0][0]*R[1][1])/(R[0][1]*R[1][0])
    print('Diagonal product divided by cross product',ratio.str(14))
    assert ratio.l>25*D and ratio.h<26*D
    assert all(x.l>0 or x.h<0 for row in R for x in row)
    print('Both diagonal entries and determinant are nonzero.')
    return indices,signs(W,R,raw),R


def independent_trace(U,z):
    # Check event-based indices against the unprojected physical monodromy.
    metric=[[25,15],[15,23]]
    inverse=[[23,-15],[-15,25]]
    def adjoint(i,j):
        a,b=i%4//2,j%4//2
        r,s=4*(1-j//4),4*(1-i//4)
        return sum(inverse[a][k]*metric[l][b]*U[r+2*l+j%2][s+2*k+i%2]
                   for k,l in product(range(2),repeat=2))/350
    # The signs of the off-diagonal blocks of the symplectic adjoint
    # are cancelled by the two velocity reversals.
    full=mm([[adjoint(i,j) for j in range(8)] for i in range(8)],U)
    tr=sum(full[i][i] for i in range(8))-4
    tr2=sum(full[i][j]*full[j][i] for i,j in product(range(8),repeat=2))
    for delta in [tr-z[0]-z[1],tr2-z[0]*z[0]-z[1]*z[1]]:
        assert delta.l<=0<=delta.h and max(abs(delta.l),abs(delta.h))*10**58<D
    print('Physical traces and the event calculation agree to better than 10^-58.')


def same(A,B):
    for i,j in product(range(2),repeat=2):
        d=A[i][j]-B[i][j]
        assert d.l<=0<=d.h


if __name__=='__main__':
    data=inputs(sys.argv[1])
    least_test(data[0],data[1],data[5],data[6])
    raw=data[:5]
    records,U=state_jets(*raw)
    coeff=recover(records,raw[4])
    indices,T,R=twist(*coeff,raw)
    independent_trace(U,indices)
    import contextlib,io
    gauge=(2,-3)
    with contextlib.redirect_stdout(io.StringIO()):
        _,T2,R2=twist(*coeff,raw,gauge)
    same(T,T2)
    same([[r*gauge[j]**2 for j,r in enumerate(row)] for row in R],R2)
    print('Changing incoming mode scales by (2,-3) preserves T and rescales b by column.')
    checks=runpy.run_path(str(Path(__file__).with_name('check.py')))
    for t,(l,h) in zip(indices,checks['PUBLIC_Z']):
        assert D*l <= t.l*10**90 <= t.h*10**90 <= D*h
    for t,(l,h) in zip(T[0]+T[1],checks['PUBLIC_T']):
        assert D*l <= t.l <= t.h <= D*h
    print('The outward indices and twist in check.py contain the calculated intervals.')
    checks['angular_test']()
    print('Conditional on the public terminal enclosures, no new flight integration.')
