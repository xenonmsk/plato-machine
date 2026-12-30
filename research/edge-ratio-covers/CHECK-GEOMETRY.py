from fractions import Fraction as F
from itertools import combinations,product
from math import prod
from random import Random
r=Random(725)
def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def add(a,b):
    n=max(len(a),len(b));return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)]
def val(a,t):
    return sum(c*t**i for i,c in enumerate(a))
half=0;branch=0;quartics=0;infinity=0;comm=0;collision_identity=0
for k in range(600):
    rr=r.sample(range(1,35),5)
    if k%4==0:rr[0]=0
    q=[F(x*r.choice((-1,1)),r.choice((1,2,3))) for x in rr]
    if len(set(x*x for x in q))!=5:continue
    for g in (1,2):
        for I in combinations(range(5),2*g+1):
            z=[-q[i] for i in I];N=len(z)
            s=[sum(prod(v) for v in combinations(z,i)) for i in range(N+1)]
            if g==1:u=[s[2],-1];# monic sign irrelevant to square
            else:u=[s[4],-s[2],1]
            W=[s[N],-s[N-2]] if g==1 else [s[5],-s[3],s[1]]
            if g==1:W=[s[3],-s[1]]
            pol=[1]
            for t in z:pol=mul(pol,[t*t,1])
            assert pol==add(mul(W,W),[0]+mul(u,u))
            assert W[0]==-prod(q[i] for i in I)
            for i,t in enumerate(z):
                ev=val(u,-t*t)
                assert ev!=0 and ev==prod(t+z[j] for j in range(len(z)) if j!=i),(g,z,ev)
            half+=1;branch+=0 in z
    # sort by absolute value, all signs retained
    q=sorted(q,key=lambda x:x*x)
    b=[x*x+1 for x in q]
    for I in combinations(range(5),4):
        i,j,k,l=I;a,b0,c,d=[q[u] for u in I]
        A=(a+b0)*(c+d);B=(a+c)*(b0+d);C=(a+d)*(b0+c)
        U=A*B;gapc=(b[j]-b[i])*(b[l]-b[k]);gapd=(b[k]-b[i])*(b[l]-b[j])
        assert 0<gapc<gapd and A*C==U+gapc and B*C==U+gapd and (A*B*C)**2==U*(U+gapc)*(U+gapd)
        quartics+=1
    # local edge commutator constant signs, any selected shared edge
    for i,j in combinations(range(5),2):
        s=q[i]+q[j]
        assert s!=0
        assert (-q[i]+q[j])*s==b[j]-b[i] and (q[i]-q[j])*s==b[i]-b[j]
        assert (b[j]-b[i])/(b[i]-b[j])==-1
        comm+=1
# exact quartic cycle pole orders, one pole -4 and all sums of even edge selections even.
orders=[]
edges=[(0,1),(2,3),(0,2),(1,3)]
for tail in product((-1,1),repeat=3):
    sig=(1,)+tail
    v=sum(-1 if sig[i]==sig[j] else 1 for i,j in edges);orders.append(v)
    infinity+=1
assert sorted(orders)==[-4,0,0,0,0,0,0,4]
for tail in product((-1,1),repeat=4):
    sig=(1,)+tail
    V=[-1 if sig[i]==sig[j] else 1 for i,j in combinations(range(5),2)]
    assert all((V[j]-V[0])%2==0 for j in range(1,10))
    infinity+=1
# actual collision identity via two rows with roots satisfying same difference;
# arbitrary signed rational factorizations, no asserted square-board existence.
for _ in range(300):
    delta=F(r.randrange(1,100))
    uu=[F(v,r.randrange(1,8)) for v in r.sample(range(10,80),5)]
    if len(set(uu))<5:continue
    q=[(u+delta/u)/2 for u in uu];t=[(u-delta/u)/2 for u in uu]
    if min(t)<=0:continue
    assert all(a*a-b*b==delta for a,b in zip(q,t))
    for i,j in combinations(range(5),2):
        v=uu[i]*uu[j];ratio=(q[i]+q[j])/(t[i]+t[j])
        assert ratio==(v+delta)/(v-delta)
        assert ratio*(v-delta)**2==v*v-delta*delta
        collision_identity+=1
print({'actual-local-half-identities':half,'one-zero-branch-halves':branch,'signed-quartic-identities':quartics,'edge-sign-commutator-controls':comm,'infinity-patterns':infinity,'two-row-collision-identity-controls':collision_identity})