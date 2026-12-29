from itertools import product,combinations
from fractions import Fraction as F
from math import comb,prod,gcd
from collections import Counter
cnt=Counter()
P=[11,13,17,19,23,29];k0=2;nc=3;LOW=3;m=1;qs=31;ks=[2,3,4];J=2
def bits(mask):return [i for i in range(len(P)) if mask>>i&1]
def choose(s,k):return [tuple(x) for x in combinations(s,k)]
def bucket(T):
    if T is None:return 0
    d=prod(P[i] for i in T);j=0;z=1
    while z<d:z*=qs;j+=1
    return j
def first(S,k):
    lo=[i for i in S if i<LOW][:m];hi=[i for i in S if i>=LOW];A=lo+hi
    return tuple(A[:k]) if len(A)>=k else None
def legal(S,T,k):
    if len(T)!=k or not set(T)<=set(S):return False
    lo=[i for i in T if i<LOW];hi=[i for i in T if i>=LOW]
    if len(lo)>m or not hi:return False
    forb={i for i in range(LOW) if i not in lo and (len(lo)<m or i<lo[-1])}|{i for i in range(LOW,hi[-1]) if i not in hi}
    return not bool(set(S)&forb)
for k in ks:
  for mask in range(1<<len(P)):
    S=bits(mask);T=first(S,k)
    tags=[A for A in choose(range(len(P)),k) if legal(S,A,k)]
    assert tags==([] if T is None else [T]);cnt['tag proofs']+=1
    for i in set(range(len(P)))-set(S):
      V=first(sorted(S+[i]),k)
      if T:assert V is not None and bucket(V)<=bucket(T)
      cnt['monotone add']+=1
def C(n,k):return comb(n,k) if 0<=k<=n else 0
def brackets(z,d):
    assert d%2==0
    return sum((-1)**i*C(z,i) for i in range(d+1)),C(z,d)
total=0
for A in product(range(nc+1),repeat=len(P)):
    tags=[first([i for i,x in enumerate(A) if x==r+1],ks[r]) for r in range(nc)]
    for T1,T2 in combinations([T for T in tags if T],2):assert not set(T1)&set(T2)
    zz=Counter(bucket(T) for T in tags if T)
    for d in (2,4):
        ug=[brackets(n,d) for n in zz.values()]
        U=prod(u for u,g in ug);L=U-sum(g*prod(u2 for j,(u2,g2) in enumerate(ug) if i!=j) for i,(u,g) in enumerate(ug))
        assert L<=int(not zz)<=U and U>=0;cnt['outer pointwise']+=1
        if L<int(not zz)<U or U>int(not zz):cnt['nontrivial bracket']+=1
    # actual marginal categorical probability weight (conditional J none)
    total+=prod(1 if x else p-J-nc for x,p in zip(A,P))
assert total==prod(p-J for p in P);cnt['categorical normalization']+=1
# Exact categorical target row law and no-collision monotone conditioning using heterogeneous cumulative caps.
# r=2 targets, independent inflated probs 1/(p-J-2+1). Conditional collision-free gives one-hot.
Pden=[p-J-1 for p in P];den=prod(Pden)
weights=[prod(1 if mask>>i&1 else Pden[i]-1 for i in range(len(P))) for mask in range(1<<len(P))]
def cap(mask,k,j):
    T=first(bits(mask),k)
    return T is None or bucket(T)>j
def sumjoint(q1,q2):
    A=[i for i in range(len(weights)) if q1(i)];B=[j for j in range(len(weights)) if q2(j)]
    mass=sum(weights[i] for i in A)*sum(weights[j] for j in B)
    nc=sum(weights[i]*weights[j] for i in A for j in B if not(i&j))
    return F(nc,mass)
b0=sumjoint(lambda i:True,lambda j:True)
for j1,j2 in product(range(5),repeat=2):
    assert sumjoint(lambda i:cap(i,ks[0],j1),lambda j:cap(j,ks[1],j2))>=b0
    cnt['collision under heterogeneous decreasing caps']+=1
# Baseline other-center law after r=1 target. Two other colors, empty restoration exact.
# For every target pattern delete columns; compare exact likelihood of two different cumulative caps.
for j1,j2 in [(1,2),(2,2),(2,4),(3,3),(4,4)]:
    weights_by_state=[]
    for A in product(range(3),repeat=len(P)):
        W=prod(1 if x else p-J-1-2 for x,p in zip(A,P))
        ok=cap(sum(1<<i for i,x in enumerate(A) if x==1),2,j1) and cap(sum(1<<i for i,x in enumerate(A) if x==2),3,j2)
        weights_by_state.append((A,W,ok))
    D=prod(p-J-1 for p in P);Z=F(sum(W for A,W,ok in weights_by_state if ok),D)
    for mask in range(1<<len(P)):
        absent=bits(mask);empty=prod(F(P[i]-J-3,P[i]-J-1) for i in absent)
        Zd=F(sum(W for A,W,ok in weights_by_state if ok and all(A[i]==0 for i in absent)),D)/empty
        assert Z<=Zd<=Z/empty;cnt['exact target pattern deletion']+=1
# Elementary symmetric tail ratio and forced bit threshold inequality with nonidentical odds, and exact weighted exponential analog.
for k in range(1,len(P)+1):
    tail=sum(weights[i] for i in range(len(weights)) if i.bit_count()>=k)
    for a in range(1<<len(P)):
        t=a.bit_count()
        f=sum(weights[i] for i in range(len(weights)) if i&a==a and i.bit_count()>=k)
        tail2=sum(weights[i] for i in range(len(weights)) if i.bit_count()>=max(0,k-t))
        assert f*prod(Pden[i] for i in bits(a))<=tail2
        cnt['forced tail']+=1
odds=[F(1,p-1) for p in P];A=sum(odds);amax=max(odds)
for j in range(1,len(P)+1):
    ej=sum(prod(odds[i] for i in T) for T in combinations(range(len(P)),j))
    em=sum(prod(odds[i] for i in T) for T in combinations(range(len(P)),j-1))
    assert j*ej>=(A-(j-1)*amax)*em;cnt['symmetric lower']+=1
# General multi-label active-column Boolean finite differences, actual low collision tags.
# Some columns supply both labels. Predicate arbitrary conjunction after fixed tag hits.
features=[3,1,2,3,0,2,1]
def f(S):
    lo=[features[i] for i in S if i<3];hi=[features[i] for i in S if i>=3]
    c=[min(1,sum(bool(x&(1<<k)) for x in lo))+sum(bool(x&(1<<k)) for x in hi) for k in (0,1)]
    return int(c[0]>=2 and c[1]>=2)
for mask in range(1<<len(features)):
    I=[i for i in range(len(features)) if mask>>i&1]
    for T in range(1,5):
        val=0
        for a in range(T):
          for V in combinations(I,a):
            val+=sum((-1)**(a-j)*f(S) for j in range(a+1) for S in combinations(V,j))
        error=(1+3**T)*C(len(I),T)
        assert val-error<=f(I)<=val+error;cnt['active multiroot brackets']+=1
# Distinct bands independent nohit with arbitrary forbidden multiplicities, exact conditional signed bracket after forced columns.
bands=[[0,1,2],[3,4,5]];forb=[1,3,0,2,1,2]
for mask in range(1<<len(P)):
    Fset=bits(mask)
    # compatible prescribed roots at forced columns not among forbidden ones.
    base=prod(F(1,P[i]) for i in Fset)
    probs=[F(forb[i],P[i]) if i not in Fset else F(0) for i in range(len(P))]
    gt=prod(1-x for x in probs)
    upper=[];gap=[]
    for bd in bands:
        U=sum((-1)**j*sum(prod(probs[i] for i in S) for S in combinations(bd,j)) for j in range(3))
        G=sum(prod(probs[i] for i in S) for S in combinations(bd,2))
        upper.append(U);gap.append(G)
    U=prod(upper);L=U-sum(gap[i]*prod(z for j,z in enumerate(upper) if j!=i) for i in range(len(bands)))
    assert base*L<=base*gt<=base*U
    cnt['conditional nohit products']+=1
# CRT literal centered integer and arbitrary h,d (including g with absorbed powers)
Q=72;lo_t=37;hi_t=221
for h in range(1,160):
    g=gcd(Q,h)
    for d in (2,3,4,5,7,9,11,13,25,35,77,121):
        actual=sum((Q*t-h)//g%d==0 for t in range(lo_t,hi_t))
        if gcd(Q//g,d)>1:assert actual==0
        else:assert abs(F(hi_t-lo_t,d)-actual)<1
        cnt['actual force CRT']+=1
# Selberg energy with nondegenerate multi-root densities g(p)=rho/p, exact Möbius diagonal.
from sympy import factorint
for rho in (2,3,4):
    p0=[11,13,17,19]
    def support(delta):return [prod(S) for k in range(len(p0)+1) for S in combinations(p0,k) if prod(S)<=delta]
    def gp(a):return prod(F(rho,int(p)) for p in factorint(a))
    def bp(a):return prod(F(rho,int(p)-rho) for p in factorint(a))
    def mu(a):return (-1)**len(factorint(a))
    for delta in (20,150,300):
        for d in [1,11,13*17]:
            S=[a for a in support(delta) if gcd(a,d)==1]
            G=sum(bp(a) for a in S)
            lam={a:F(mu(a))*bp(a)/gp(a)*sum(bp(b) for b in S if a*b<=delta and gcd(a,b)==1)/G for a in S}
            assert lam[1]==1
            for b in S:assert sum(lam[a]*gp(a) for a in S if a%b==0)==F(mu(b))*bp(b)/G
            assert sum(lam[a]*lam[b]*gp(a*b//gcd(a,b)) for a in S for b in S)==1/G
            cnt['exact Selberg energy']+=1
# Directed rational logarithms for the Chernoff exponents.
def logI(x,N=80):
    z=(x-1)/(x+1);assert 0<=z<1
    p=z;s=F(0)
    for j in range(N):s+=p/(2*j+1);p*=z*z
    return 2*s,2*(s+p/((2*N+1)*(1-z*z)))
l2,u2=logI(F(2))
for b in (F(1,2),F(9,10)):
    xlo=b/u2;xhi=b/l2
    ll,_=logI(2*xlo)
    upper=b-F(1,2)+xhi-xlo*ll
    assert upper<F(465,1000);cnt['Chernoff endpoint exact']+=1
# DHR numeric algebra and f2 divisor tail expected exponent exact
a=F(999,1000);mu0=F(1403,100);zeta=F(4,5)
assert a*mu0>14 and (1+zeta)*mu0-15+(14+zeta)*F(21,5)==F(36207,500)<73
for i in range(281,525):
    xi=F(i,10);v=(xi+xi/zeta-1)/a;u=(zeta+1-zeta/xi)/a
    assert 1/a<u<v<118 and v*(a-1/u)==xi-1 and v*(a-1/u)>1
    cnt['DHR exact parameters']+=1
for e in range(1,300):
    total=(e+1)**2;mean=F(sum(j*(2*j+1) for j in range(e+1)),total)
    assert mean==F(e*(4*e+5),6*(e+1))<=F(3,4)*e
    cnt['f2 local mean']+=1
print(dict(cnt));print('independent exact critical bracket/CRT/energy controls PASS')
