"""A second, integer-arithmetic certificate for E2. No third-party imports."""
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod
from functools import lru_cache
if not __debug__:
    raise RuntimeError("Assertions are part of the certificate. Use python without -O.")


def det(M):
    if not M:
        return 1
    return sum((-1)**k * x * det([r[:k] + r[k+1:] for r in M[1:]])
               for k, x in enumerate(M[0]) if x)


def vp(x, p=2):
    if x == 0:
        return 10**6
    n, d = x.numerator, x.denominator
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    while d % p == 0:
        d //= p
        v -= 1
    return v


def red(t, m):
    return t.numerator * pow(t.denominator, -1, m) % m


def span(values):
    S = {0}
    for x in values:
        S |= {v ^ x for v in S}
    return S


def rank(rows):
    pivots = {}
    for v in rows:
        while v:
            i = v.bit_length()
            if i in pivots:
                v ^= pivots[i]
            else:
                pivots[i] = v
                break
    return len(pivots)


def algebra(*rel):
    """Exact quotient of Q[X] by X^d-sum(rel[i] X^i)."""
    n = len(rel)
    class Element:
        def __init__(self, t=0):
            if isinstance(t, Element):
                self.a = t.a
            elif isinstance(t, (list, tuple)):
                self.a = tuple(map(F, t)) + (F(0),)*(n-len(t))
                assert len(self.a) == n
            else:
                self.a = (F(t),) + (F(0),)*(n-1)

        def __repr__(self):
            return '[' + ','.join(str(c) for c in self.a) + ']'

        def __eq__(self, t):
            return self.a == Element(t).a

        def __hash__(self):
            return hash(self.a)

        def __add__(self, t):
            return Element([u+v for u,v in zip(self.a, Element(t).a)])

        __radd__ = __add__

        def __neg__(self):
            return Element([-u for u in self.a])

        def __sub__(self, t):
            return self + (-Element(t))

        def __rsub__(self, t):
            return t + (-self)

        def __mul__(self, t):
            if isinstance(t, (int, F)):
                return Element([u*t for u in self.a])
            v = Element(t).a
            h = [0]*(2*n-1)
            for i,u in enumerate(self.a):
                for j,w in enumerate(v):
                    h[i+j] += u*w
            for i in range(len(h)-1,n-1,-1):
                for j,e in enumerate(rel):
                    h[i-n+j] += e*h[i]
            return Element(h[:n])

        __rmul__ = __mul__

        def matrix(self):
            return [list(z) for z in zip(*[(self*Element([0]*j+[1])).a for j in range(n)])]

        def norm(self):
            return det(self.matrix())

        def inv(self):
            M = self.matrix()
            d = det(M)
            v = Element([F((-1)**j * det([r[:j]+r[j+1:] for r in M[1:]]),d)
                         for j in range(n)])
            assert self*v == 1
            return v

        def __truediv__(self, t):
            if isinstance(t, (int,F)):
                return self*F(1,t)
            return self*t.inv()

        def __rtruediv__(self, t):
            return t*self.inv()

        def __pow__(self, n):
            if n < 0:
                return self.inv()**(-n)
            x,w=self,Element(1)
            while n:
                if n&1:
                    w=w*x
                n>>=1
                x=x*x
            return w

    return Element,Element([0,1])


def at(coeff, x):
    result=0
    for t in reversed(coeff):
        result=result*x+t
    return result


K,z = algebra(-207,12,12,0)
A = [207,-12,-12,0,1]
Aprime = [-12,-24,0,4]
assert at(A,z)==0
beta=(-z*z+6*z+21)/2
D=(z*z+2*z-1)/2
R=[-24*beta,-16*beta,K(-384)]
k0=-384*beta
U=[K(-1),(-5745*z**3+20345*z**2+27155*z-220619)/4,
   (-z**2+6*z-11)/2,(19*z**3-43*z**2-245*z+1057)/4,
   (z**3+45*z**2-315*z+693)/12,(-4*z**3+3*z**2+90*z-303)/6]


def isprime(p):
    return p>1 and all(p%d for d in range(2,isqrt(p)+1))


def norm2(a,b,c):
    return det([[a,0,-207*c,-207*b],[b,a,12*c,12*b-207*c],
                [c,b,a+12*c,12*b+12*c],[0,c,b,a+12*c]])


def polynomial_checks():
    # Clear denominators. The identities in the parameter u have degree <= 30.
    # The transfer to the T-coordinate has degree <= 4 in v after clearing.
    for u in range(2,33):
        H=48*(u*u+16*u+10)*(3*u*u-2)
        d=(5*u+4)*(3*u+2)*(u-1)
        r=u*u-2*u-2
        M=3*u*u+4*u+2
        n=-3*u*(u+1)*(u+2)*(2*u+1)*(3*u*u-2)*(u*u+16*u+10)
        den=4*d*r*M
        v=F(8*d,H)
        g=(1-15*v)**2+144*v*v*(1-16*v)*(1-24*v)
        assert H*(1-16*v)==(4*M)**2
        assert H*(1-24*v)==(12*r)**2
        assert H*(1-F(384,25)*v)==F(12*(5*u*u+8*u+2),5)**2
        assert g==144*v*v*(1-16*v)*(1-24*v)*(1+F(n,den)**2)
    theta=27*beta/(beta-24)
    q=[629856,-34992,2025,106,1]
    assert at(q,theta)==0
    for v in range(5):
        T=F(27,1-24*v)
        g=(1-15*v)**2+144*v*v*(1-16*v)*(1-24*v)
        assert 64*T**4*g==9*at(q,T)
        assert 1-beta*v==27*(T-theta)/((27-theta)*T)
    print("Parameter and earlier coordinate identities passed")


def minkowski():
    # The sign is clear from A=(z^2-7)^2+2(z-3)^2+140.
    assert all(at(A,n)%7 for n in range(7))
    for a,c in product(range(7),repeat=2):
        _,u=algebra(-c,-a)
        assert any(red(v,7) for v in at(A,u).a)   # irreducibility
    assert at(Aprime,z).norm()==2**11*3**5*3011
    assert isprime(3011)
    mu=(z**3+3*z**2-3*z-21)/12
    nu=(-z**3+3*z**2+3*z-9)/12
    assert at([144,-144,42,-2,1],mu)==0
    assert at([222,-206,57,0,1],nu)==0
    assert abs(det([u.a for u in [K(1),z,mu,nu]]))==F(1,24)
    # Upper bound with pi > 3.14
    assert 2**11*3**5*3011*(F(24,256)*(4/F(314,100))**2/24)**2 < 246**2
    ideals=[(5,(2,4)),(5,(3,3))]
    for p in [5,7,11,13]:
        for a,c in product(range(p),repeat=2):
            if any((i*i+a*i+c)%p==0 for i in range(p)):
                continue
            _,u=algebra(-c,-a)
            if all(red(v,p)==0 for v in at(A,u).a):
                assert (p,(a,c)) in ideals
    assert not any(at(A,i)%5==0 for i in range(5))
    for p in range(7,246):
        if isprime(p):
            ideals.extend((p,i) for i in range(p) if at(A,i)%p==0)
    assert len(ideals)==54
    rows=[]
    for a,b,c in product(range(-8,9),range(-8,9),range(9)):
        if not (a or b or c):
            continue
        n=norm2(a,b,c)
        n//=2**vp(n)*3**vp(n,3)
        bits=0
        for j,(p,r) in enumerate(ideals):
            if n%p:
                continue
            if p==5:
                h,l=r
                if (a-c*l)%5 or (b-c*h)%5 or n%625==0:
                    continue
                assert n%25==0
                n//=25
            else:
                if (a+b*r+c*r*r)%p or n%(p*p)==0:
                    continue
                n//=p
            bits|=1<<j
        if n==1 and bits:
            rows.append(bits)
    assert rank(rows)==54
    print("Class group modulo S and doubling: 54 small primes, relation rank 54")
    for h in U+[D,beta]:
        # Membership in the displayed lattice of integral elements.
        u=(h.a[2]*4+h.a[3]*12)/2
        v=(h.a[2]*4-h.a[3]*12)/2
        assert all(c.denominator==1 for c in (h-u*mu-v*nu).a)
    assert [h.norm() for h in U]==[1,1,256,4,6,96]
    assert D.norm()==2500 and beta.norm()==55296
    assert [(R[i]-R[j]).norm() for i,j in [(0,1),(0,2),(1,2)]]==[2**23*3**3,2**20*3**4,2**22*3**6]
    assert det([(beta**i).a for i in range(4)])!=0
    assert at([55296,-5760,369,-30,1],beta)==0
    assert at([-5760,738,-90,4],beta).norm()==2**19*3**9*3011


class Dyadic:
    def __init__(self,e):
        self.e=e
        self.K,self.pi=algebra(-2,2*e)
        # Both polynomials are Eisenstein. Lift one root of A to this local field.
        Y=[self.K(1)]
        for m in range(1,14):
            step=self.pi**m
            Y=[y for y0 in Y for y in (y0,y0+step) if self.val(at(A,y))>m]
        for y in Y:
            if self.val(at(A,y))>2*self.val(at(Aprime,y)):
                break
        else:
            raise ValueError('Hensel start missing')
        for m in [12,24,48,80,80,80]:
            y=y-at(A,y)/at(Aprime,y)
            y=self.K([red(t,2**m) for t in y.a])
        self.N=self.val(at(A,y))-self.val(at(Aprime,y))
        assert self.N>=100 and self.val(at(A,y))>2*self.val(at(Aprime,y))
        assert self.val(2*y.a[1]*(self.pi-e)) < self.N
        self.z=y
        self.units=[self.K([i,j]) for i in range(1,8,2) for j in range(4)]
        self.squares=list({(red((u*u).a[0],8),red((u*u).a[1],4)):u*u for u in self.units}.values())
        self.ids={self.raw(self.K(1)):0}
        for u in [self.pi]+self.units:
            if self.raw(u) in self.ids:
                continue
            bit=len(self.ids)
            h={self.raw(self.K([i,j])*self.pi**k*u):code|bit
               for (i,j,k),code in self.ids.items()}
            assert len(h)==bit and set(h).isdisjoint(self.ids)
            self.ids.update(h)
        assert len(self.ids)==16

    def val(self,u):
        a,b=self.K(u).a
        return min(2*vp(a),2*vp(b)+1)

    @lru_cache(maxsize=None)
    def raw(self,u):
        h=self.val(u)
        assert h<10**5
        v=u/self.pi**h
        return min((red(a,8), red(b,4), h%2)
                   for a,b in [(v*t).a for t in self.squares])

    def elem(self,t):
        return at(K(t).a,self.z)

    def w(self,t):
        t=K(t)
        if t==0:
            return 10**5
        h=self.val(self.elem(t))
        assert self.N+2*min(map(vp,t.a))>h+4
        return h

    @lru_cache(maxsize=None)
    def code(self,t):
        self.w(t)
        return self.ids[self.raw(self.elem(t))]

    def normclasses(self):
        # For D' a nonsquare unit, a primitive norm has valuation at most 4.
        e=self.w(D)
        assert e%2==0 and self.code(D)!=0
        d=self.elem(D)/self.pi**e
        # Unit square classes use a mod 8, b mod 4. A norm needs 9 digits.
        self.norms=set()
        for i,j in product(range(32), range(16)):
            t=self.K([i,j])
            for s in [t*t-d,1-d*t*t]:
                assert self.val(s)<=4
                self.norms.add(self.ids[self.raw(s)])
        assert len(self.norms)==8

    def hilbert(self,t):
        return 1 if self.code(t) in self.norms else -1


class Ternary:
    def __init__(self):
        # A(3u)/9 is simple at 2 mod 3. The residual Newton slope is -1/3.
        r=2
        for k in range(1,48):
            r,=[j for j in [r,r+3**k,r+2*3**k] if at(A,3*j)%3**(k+3)==0]
        self.z=3*r
        assert vp(at(A,self.z),3)>=50 and vp(at(Aprime,self.z),3)==1

    def code(self,t):
        u=at(K(t).a,self.z)
        e=vp(u,3)
        assert 49+min(vp(c,3) for c in K(t).a)>e
        return (e&1)+2*(red(u/F(3)**e,3)-1)


def fec(t,p):
    return pow(red(t,p),(p-1)//2,p) in [0,1]


def finite_chars(p,M):
    # Both primes factor as 1 + 3 and do not divide the polynomial discriminant.
    r,=[i for i in range(p) if at(A,i)%p==0]
    assert at(Aprime,r)%p
    K3,z3=algebra(-r**3+12*r+12,12-r*r,-r)
    def square(x):
        w=K(x).a
        return fec(at(w,r),p) and fec(K3(at(w,z3)).norm(),p)
    candidates=[]
    for v in range(p+1):
        n,d,k=(v,1,1) if v!=p else (1,0,-16)
        if all(fec(k*(d+n*t),p) for t in [-16,-24,F(-384,25)]):
            candidates.append(k*(d-n*beta))
    return {m:q for m,q in M.items() if any(square(q*x) for x in candidates)}


def point_sieve(a,b):
    M={}
    for m in range(64):
        v=prod((U[i] for i in range(6) if m>>i&1),start=K(1))
        n=v.norm()
        assert n.denominator==1 and n>0
        if isqrt(n.numerator)**2==n and not a.code(v):
            M[m]=v
    assert sorted(M)==[0,2,53,55]
    M=finite_chars(29,M)
    assert sorted(M)==[0,55]
    M=finite_chars(43,M)
    assert sorted(M)==[0]
    assert all(b.code(1-v*beta)!=0 and b.w(1-v*beta)<6
               for v in range(32) if v%2 or v%8==4)
    print("Point classes: 64 -> 4 -> 2 -> 1. Dyadic exclusions verified.")


def pclasses(X):
    w=[X-r for r in R]
    if K(0) in w:
        i=w.index(K(0))
        w[i]=w[(i+1)%3]*w[(i+2)%3]
    return w[0],w[1]


def poly(X):
    return prod(X-r for r in R)


def combination(V,m):
    t=0
    for i,v in enumerate(V):
        if (m>>i)&1:
            t^=v
    return t


def kummer(a,b,c):
    triples=[pclasses(R[0]),pclasses(R[1]),pclasses(K(0)),(1,D),(D,1),(-2,1)]
    allS=set(range(4096))
    columns=[]
    basis=[]
    for i,place in enumerate([a,b,c]):
        n=4 if i<2 else 2
        def pair(t):
            return place.code(t[0])+(place.code(t[1])<<n)
        xs=[R[0],R[1]]+[[K(0),K(96)],[K(4),R[1]+8],[]][i]
        u=[place.code(h) for h in U]
        assert all(X in R or place.code(poly(X))==0 for X in xs)
        imgs=[pair(pclasses(X)) for X in xs]
        assert rank(imgs)==len(imgs)
        positions={combination(imgs,m):m for m in range(1<<len(imgs))}
        coords=[positions[pair(t)] for t in triples]
        if i<2:
            assert coords[2]>>2==[1,0][i]
            assert (coords[4]^coords[5])>>2==1
        columns.append([pair(t) for t in triples])
        basis.append(u)
        labels=u+[q<<n for q in u]
        allS={m for m in allS if combination(labels,m) in positions}
        assert len(allS)==[256,256,64][i]
        print("Local",i+1,"basis coordinates",coords,"upper dimension",len(allS).bit_length()-1)
    assert rank([r+(s<<8)+(t<<16) for r,s,t in zip(*columns)])==6
    assert rank([r+(s<<4)+(t<<8) for r,s,t in zip(*basis)])==6
    # At the 3-adic cubic place z reduces to 0, so D and -2 are squares.
    # Beyond S all specified pairs have even valuations and are unramified.


def five(h):
    # The only place over 5 at which D is nonunit.
    E,t=algebra(-4,-2)
    def w(y):
        return min(vp(x,5) for x in y.a)
    def cut(y,n):
        return E([red(c,5**n) for c in y.a])
    v=t
    for n in [2,4,8,16,32]:
        v=cut(v-at(A,v)/at(Aprime,v),n)
    assert w(at(A,v))>=32 and w(at(Aprime,v))==0
    def valuation_and_class(y):
        g=at(y.a,v)
        e=w(g)
        assert 32+min(vp(c,5) for c in y.a)>e
        return e,fec((g/F(5)**e).norm(),5)
    assert valuation_and_class(D)==(2,False)
    assert valuation_and_class(h)[0]==-1
    return valuation_and_class


def cassels(a,b):
    for loc in [a,b]:
        loc.normclasses()
    # Pair A,B
    h5=(-3*z*z-6*z+9)/10
    test5=five(h5)
    C0=(R[2]-R[1])/D
    for i,h in enumerate([(-5*z**3+3*z**2-21*z-9)/12,-z*z-3*z+2,h5]):
        g=D*(h+C0/h)**2+4*(R[1]-R[0])
        if i<2:
            place=[a,b][i]
            assert place.code(g)==0
            assert place.hilbert(h)==-1
        else:
            e,sq=test5(g)
            assert e%2==0 and sq
            # Unramified nonsquare D/25 and odd valuation of h: symbol -1.
    # C,A and C,B
    a1=(-z**3-6*z*z+15*z+120)/3
    b1=(-z**3-9*z*z-15*z-15)/6
    a3=(-z**3+3*z*z-3*z+33)/6
    b3=(z*z+4*z-17)/2
    G1=R[2]-R[1]
    G3=R[0]-R[1]
    assert a1*a1+2*b1*b1==G1 and a3*a3+2*b3*b3==G3
    for i,loc in enumerate([a,b]):
        w=loc.w
        x=R[1]+(R[1]-R[0])*(R[1]-R[2])/8
        v=[(x-R[j])/[-2,1,-2][j] for j in range(3)] if i else [1,-2,1]
        q=[229*z+515,-178*z-198,194*z-230] if i else [K(-1),187-457*z,K(1)]
        prec=[w(t*t-u)-w(2*t) for t,u in zip(q,v)]
        assert all(prec[j]>w(2*q[j]) for j in range(3))
        L1=a1*q[1]+2*b1*q[2]-G1*i
        L2=q[2]-q[0]
        L3=a3*q[1]+2*b3*q[0]-G3*i
        pr=[min(w(a1)+prec[1],w(2*b1)+prec[2]),
            min(prec[0],prec[2]),min(w(a3)+prec[1],w(2*b3)+prec[0])]
        assert all(p>w(l)+4 for p,l in zip(pr,[L1,L2,L3]))
        assert loc.hilbert(L2*L3)==[-1,1][i]
        assert loc.hilbert(L1*L3)==-1
        print("Dyadic", i+1, "tangent valuations", [w(L1),w(L2),w(L3)],
              "precision", [min(p,32) for p in pr])
    print("Cassels signs: AB -1, CA -1, CB +1")


def logarithms(a,b):
    for i,place in enumerate([a,b]):
        w=place.w
        n=[7,3][i]
        assert w(beta)==[11,0][i] and w(k0)==[25,14][i]
        assert w(40+beta)==[6,0][i] and min(map(w,R))>=2*n
        if i:
            assert w(beta-1)==2
        Xs=[K(0),K(4),R[1]+8] if i else [K(0),K(96)]
        depths=[]
        for X in Xs:
            f=poly(X)
            assert place.code(f)==0
            slope=sum((X-R[j])*(X-R[(j+1)%3]) for j in range(3))/(2*f)
            Y=slope**2*f+sum(R)-2*X
            h=(X-Y)*slope-1
            assert h*h*f==poly(Y)
            J=Y*Y/(h*h*f)
            assert w(J)%2==0
            depth=n+w(J)//2
            assert w(Y)-2*n==-2*depth
            depths.append(depth)
            if i and X==0:
                assert w(-Y/(2*h*k0)-1)>=2
            if i and X==4:
                assert w(J-1)==2
        assert depths==[[3,4],[5,3,4]][i]
        print("Dyadic",i+1,"double abscissa valuations",[-2*d for d in depths],
              "log valuations",[d-n-2 for d in depths])


if __name__ == "__main__":
    polynomial_checks()
    minkowski()
    a,b,c=Dyadic(0),Dyadic(1),Ternary()
    point_sieve(a,b)
    kummer(a,b,c)
    cassels(a,b)
    logarithms(a,b)
    print("PASS independent")
