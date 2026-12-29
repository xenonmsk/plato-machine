from fractions import Fraction as F
from itertools import product,combinations
from math import gcd,lcm,isqrt,prod
from collections import Counter
import sympy as sp

def crt(cs):
    x=0;m=1
    for p,r in cs:
        assert gcd(m,p)==1
        x+=m*((r-x)*pow(m,-1,p)%p);m*=p
    assert all(x%p==r%p for p,r in cs)
    return x,m

def divisors(n):return sp.divisors(n)
def tau(n):return int(sp.divisor_count(n))
def sfloor(v,p):
    x=0
    while v%p==0:v//=p;x+=1
    return x
def selval(v,ps):
    return prod(p**sfloor(v,p) for p in ps)

# Actual marked progressions. A small illustrative board, not the asymptotic q/height.
# All fixed marked factors p>H. Q-support saturation, exact normalized force incl p|M.
physical=forces=late=failchecks=0
Q=2**7*3**5*5**3
H=10
M0=Q
D={7:[23,29,53,59],9:[31,37,43,47]}
cs=[(Q,0)]+[(p,h) for h,ps in D.items() for p in ps]
a,M=crt(cs)
assert M==Q*prod(p for ps in D.values() for p in ps)
for t in range(1,15):
    n=a+M*t
    for h in range(1,151):
        g0=gcd(Q,h);Z=M//Q;g=gcd(M,a-h);v=(n-h)//g
        assert gcd(M//g,(a-h)//g)==1
        assert g==g0*gcd(Z,a-h)
        if h<=H:
            assert selval(n-h,[2,3,5])==g0
            assert gcd(v,Q)==1
            if h not in D:assert gcd(Z,a-h)==1
            assert tau(selval(n-h,[2,3,5,11,13,17,19]))==tau(g0)*tau(selval(v,[11,13,17,19]))
            physical+=1
        if h in D:
            assert prod(D[h])==gcd(Z,n-h)
            assert tau(prod(D[h]))==2**len(D[h])>h+2
            # This product is a divisor certificate, no need to factor n-h.
            assert (n-h)%prod(D[h])==0
            failchecks+=1
        if h>H and gcd(Z,a-h)>1:
            assert h>=min(p for ps in D.values() for p in ps);late+=1
        # component test all d, including marked powers and saturated small primes
        for d in (2,3,4,5,7,9,11,13,17,19,23,29,31,37,41,43,47,53,59,23**2,11*29,3**6):
            if gcd(d,M//g)>1:assert v%d!=0
            else:
                r=(-((a-h)//g)*pow(M//g,-1,d))%d
                assert (v%d==0)==(t%d==r)
            forces+=1

# Heterogeneous blocked LOW central labels, one-hot categorical relation.
# J' has labels outside the small central and shares slots under tiny primes.
cent=[2,3,4,5]
j=[1,8,18,26]
categorical=blocked=targettests=0
for p in (7,11,13,17,19):
    J={h%p for h in j};allowed=[x for x in range(p) if x not in J]
    C=[h for h in cent if h%p in allowed]
    assert len({h%p for h in C})==len(C)
    blocked+=len(cent)-len(C)
    for r in range(len(cent)+1):
      for T in combinations(cent,r):
        slots=[h for h in T if h in C];O=[h for h in C if h not in T]
        u=F(1,p-len(J)-len(slots)+1)
        mass=Counter()
        for bits in product([0,1],repeat=len(slots)):
            if sum(bits)>1:continue
            w=prod(u if b else 1-u for b in bits)
            mass[bits]+=w
        z=sum(mass.values())
        for bits,w in mass.items():
            ratio=w/z
            exp=F(1,p-len(J)) if sum(bits) else F(p-len(J)-len(slots),p-len(J))
            assert ratio==exp;categorical+=1
        for h in slots:
            # fixed target hit suppresses all other hit slots.
            assert len([c for c in O if h%p==c%p])==0
            # no-target column restore probability given excluded target labels
            p_no=F(p-len(J)-len(slots)-len(O),p-len(J)-len(slots))
            assert p_no>=1-F(len(cent),p-len(J)-len(slots))
            targettests+=1

# Extra nohit conditional forced actual head labels, ordinary/reduced.
# Test exact CRT labels and product upper/lower gap including overlap.
extra=deletions=brackets=0
A={1,2,3}; FHEAD={4,5,6}; raw=7
for ps in [(11,13),(13,17),(17,19,23)]:
    for reduced in (False,True):
        spaces=[tuple(x for x in range(p) if not reduced or x!=raw) for p in ps]
        for forcedinds in range(1<<len(ps)):
            inds=[j for j in range(len(ps)) if forcedinds>>j&1]
            cnt=both=head=0
            for state in product(*spaces):
                okhead=all(state[j] in FHEAD for j in inds)
                okA=all(x not in A for x in state)
                cnt+=1;both+=okhead and okA;head+=okhead
            den=prod(len(u) for u in spaces)
            VA=prod(F(len(u)-len(A),len(u)) for u in spaces)
            want=VA*prod(F(len(FHEAD),len(spaces[j])-len(A)) for j in inds)
            assert F(both,den)==want;extra+=1
            assert F(head,den)==prod(F(len(FHEAD),len(spaces[j])) for j in inds)
            if inds:
                # physical head constraints force A-event to be automatic in selected columns.
                de=prod(F(len(u)-len(A),len(u)) for j,u in enumerate(spaces) if j not in inds)
                assert F(both,head)==de
                deletions+=1
    for state in product(*[range(p) for p in ps]):
        # Whole-band truncated degree even2; distinct band grouping if length3.
        n0=sum(x in A for x in state[:2]);n1=sum(x in A for x in state[2:])
        U0=1-n0+n0*(n0-1)//2;L0=1-n0
        U1=1-n1+n1*(n1-1)//2;L1=1-n1
        gap0=U0-L0;gap1=U1-L1
        I=int(all(x not in A for x in state))
        assert U0*U1>=I>=U0*U1-gap0*U1-U0*gap1
        assert U0>=0 and U1>=0;brackets+=1

# Primitive quadratic character projection. Every component character primitive mod its prime.
# Model base fixed unit modulo5; variable product 7*11*13; compare arbitrary signed weights.
qbase=5;Qs=[7,11,13]
states=list(product(*[range(1,p) for p in Qs]))
mods=[()] + [tuple(c) for r in range(1,4) for c in combinations(range(3),r)]
def leg(x,p):return 1 if pow(x,(p-1)//2,p)==1 else -1
projection=adverse=0
for trial in range(30):
    terms=[]
    for J in mods:
        for j in range(1,4):
            c=tuple((trial*(i+1)+j)%(Qs[i]-1)+1 for i in J)
            val=(trial+j+len(J))%7-3
            terms.append((J,c,val))
    W=[sum(v for J,c,v in terms if all(st[i]==u for i,u in zip(J,c))) for st in states]
    for K in mods:
      for basechi in (False,True):
        sgn=leg(2,qbase) if basechi else 1
        avg=F(sum(sgn*prod(leg(st[i],Qs[i]) for i in K)*w for st,w in zip(states,W)),len(states))
        exact=F(0)
        for J,c,val in terms:
            if set(K).issubset(J):
                tab=dict(zip(J,c))
                exact+=F(sgn*val*prod(leg(tab[i],Qs[i]) for i in K),prod(Qs[i]-1 for i in J))
        assert avg==exact
        assert abs(avg)<=F(sum(abs(x) for x in W),len(W))
        projection+=1
# Exact adversarial signed mean0 but correlation1; cannot replace E|W| by |EW|.
w=[leg(st[0],Qs[0]) for st in states]
assert sum(w)==0 and sum(x*x for x in w)==len(w);adverse+=1

# Positive shortened weights: integer s exact. Enumerate actual d and local mass.
moment=0
for n in range(1,651):
 for s in (1,2,3):
    wt=[]
    for d in divisors(n):
        bz=prod((e+1)**s-e**s for e in sp.factorint(d).values())
        wt.append((d,bz))
    total=tau(n)**s
    assert sum(v for d,v in wt)==total
    v=2**(s+2)
    kept=sum(m for d,m in wt if d**v<=n**(v-1))
    assert kept*v>=total;moment+=1

# Rational directed parameters for arbitrary TRUE PASS rows; s=3/2 sqrt8 upper via square.
assert F(2829,1000)**2>8
for g,b,rho in [(F(49,100),F(1),F(505,1000)),(F(5,100),F(1,10),F(949,1000)),(F(1,4),F(1,2),F(74,100))]:
    assert 0<g<F(1,2) and F(1,2)<rho<1-g
    assert g+(1-rho)*(F(2829,1000)-1)<b*F(3,2)
assert 4288**10>2**21*1000**10
assert F(4288,1000)-1<F(299,100)*F(11,10)

# Previously recorded exact control, NOT a new range or asymptotic example.
n=410810400;F14=[1,2,3,4,5,6,8,9,10,12,16,18,20,24]
assert all(n%f==0 for f in F14)
vs=[n//f-1 for f in F14]
facts=[sp.factorint(v) for v in vs]
assert facts[0]=={410810399:1}
assert facts[1]=={4871:1,42169:1}
assert all(all(e==1 and p>29 for p,e in ff.items()) for ff in facts)
assert all(gcd(x,y)==1 for x,y in combinations(vs,2))
assert tau(n-2)==8>4
# Every selected prime power<=29 passes; exact old full physical selected bound and global late elementary.
ps=list(sp.primerange(2,30))
for h in range(1,40538):
    assert tau(selval(n-h,ps))<=h+2
assert 4*n<(40538+2)**2

print('physical selected/forced divisors/marker late/actual strict',physical,forces,late,failchecks)
print('heterogeneous one-hot laws/blocked center occurrences/target restorations',categorical,blocked,targettests)
print('extra nohit exact joined probabilities/forced deletions/pointwise actual brackets',extra,deletions,brackets)
print('primitive Fourier exact signed projections/zero-mean adverse',projection,adverse)
print('positive short-divisor exact moments',moment,'directed parameter examples=3 strict late bound pass')
print('historical prime/P2 true fail n',n,'tau(n-2)=',tau(n-2),'selected powers rows=40537; no finite root scan')
