#!/usr/bin/env python3
"""B3005 exact finite controls; not a whole-interval/root proof."""
from fractions import Fraction as F
from math import comb,gcd
from itertools import product,combinations
from collections import Counter
import json

def prod(q):
    z=F(1)
    for x in q:z*=x
    return z

def logbounds(x,N=100):
    assert x>1
    z=(x-1)/(x+1);s=sum(2*z**(2*j+1)/F(2*j+1) for j in range(N))
    return s,s+2*z**(2*N+1)/(F(2*N+1)*(1-z*z))

def rate(b,rho):
    l,u=logbounds(F(2));k0=b/u;k1=b/l;assert k0>rho
    return k0*logbounds(k0/rho)[0]-k0+rho,k1*logbounds(k1/rho)[1]-k1+rho
def directed():
    specs=[(F(1,2),F(49,100),F(101,200),F(1,2000),F(455,1000),F(44,100)),
           (F(9,10),F(9,100),F(181,200),F(1,1000),F(82,100),F(1,100))]
    rows=[]
    for b,g,rho,eps,exp,rare in specs:
        I=rate(b,rho); I0=rate(b,F(1,2))
        assert F(1,2)<=b<1 and 0<g<min(b,F(1,2)) and F(1,2)<rho<1-g
        assert I0[0]>I[1]+3*eps
        assert g-I[1]-eps>rare and b-I[1]-2*eps>exp
        sc=10**9
        rows.append(dict(b=str(b),gamma=str(g),rho=str(rho),eps=str(eps),
          rate_lower_nano=int(I[0]*sc),rate_upper_nano=int(I[1]*sc)+1,
          sel_lower_nano=int(I0[0]*sc),sel_upper_nano=int(I0[1]*sc)+1,
          Z_exp=str(exp),rare_exp=str(rare)))
    return rows

def bits(ps):
    for x in product(range(2),repeat=len(ps)):
        yield x,prod(p if u else 1-p for p,u in zip(ps,x))
def ej(bs,j):return sum((prod(t) for t in combinations(bs,j)),F(0))
def hetero():
    tests=0
    for ps in ([F(1,7),F(2,5),F(3,8)],[F(1,12),F(1,9),F(4,7),F(7,8)],[F(1,4),F(3,4),F(1,3),F(2,3),F(2,5)]):
        m=len(ps);bs=[p/(1-p) for p in ps]
        for a in ([F(1)]*(m+1),[F(m+1-j,m+1) for j in range(m+1)],[F(j%3,2) for j in range(m+1)]):
            aa=a+[F(0)]
            def K(x):
                us=[(p-t)/(1-p) for p,t in zip(ps,x)]
                return sum(a[j]*ej(us,j) for j in range(m+1))
            K0=K((0,)*m);assert K0>0
            e1=e2=F(0);t1=sum(a[j]**2*ej(bs,j) for j in range(m+1));t2=F(0)
            for i,p in enumerate(ps):
                others=bs[:i]+bs[i+1:]
                t2+=p*sum((aa[j]-aa[j+1])**2*ej(others,j) for j in range(m))
            for x,w in bits(ps):
                Z=sum(x); V=K(x);e1+=w*V**2;e2+=w*Z*V**2
                assert (1-Z)*(V/K0)**2<=int(Z==0);tests+=1
            assert e1==t1 and e2==t2
    for T in range(60):assert sum((-1)**j*comb(T,j) for j in range(T+1))==(T==0)
    return dict(kernel_cells=tests,head_selector=60)

def physical_crt():
    Q=36; primes=(5,7,11,13,17);sel=primes[:3];ex=primes[3:];M=int(prod(primes))
    assert gcd(Q,M)==1
    cnt=Counter();tags=Counter()
    caps=list(product(range(3),[(1,1,0,0),(2,2,1,0),(1,2,1,1),(3,2,1,0)]))
    for t in range(M):
        n=Q*(t+2*M)
        if any((n-1)%p==0 for p in sel):continue
        X=[sum((n-h)%p==0 for p in sel) for h in (2,3)]
        V=[sum((n-h)%p==0 for p in ex) for h in (2,3)]
        O=sum((n-4)%p==0 for p in sel)
        for oc,(c1,c2,l1,l2) in caps:
            key=(oc,c1,c2,l1,l2)
            if O<=oc and X[0]<=c1-l1 and X[1]<=c2-l2:cnt[key,"S"]+=1
            if O<=oc and X[0]+V[0]<=c1 and X[1]+V[1]<=c2:
                cnt[key,"upper"]+=1
                tag=tuple((p,h) for p in primes for h in (2,3) if (n-h)%p==0)
                assert len({p for p,h in tag})==len(tag);tags[key,tag]+=1
    cases=0;tc=0
    for oc,(c1,c2,l1,l2) in caps:
        key=(oc,c1,c2,l1,l2);den=num=0
        for hi in product(*[range(p) for p in sel]):
            if any(x==1 for x in hi) or sum(x==4 for x in hi)>oc:continue
            y=[sum(x==h for x in hi) for h in (2,3)]
            if y[0]<=c1-l1 and y[1]<=c2-l2:den+=13*17
            for extra in product(*[range(p) for p in ex]):
                z=[sum(x==h for x in extra) for h in (2,3)]
                num+=all(y[i]+z[i]<=(c1,c2)[i] for i in (0,1))
        assert den==cnt[key,"S"] and num==cnt[key,"upper"]
        exact=0
        for (k,tag),actual in tags.items():
            if k!=key:continue
            td=dict(tag)
            assert all(sum(h==u for _,h in tag)<=c for u,c in [(2,c1),(3,c2)])
            cs=0
            for hi in product(*[[td[p]] if p in td else [x for x in range(p) if x not in (1,2,3)] for p in sel]):
                if sum(x==4 for x in hi)<=oc:cs+=1
            assert cs*prod(1 if p in td else p-2 for p in ex)==actual
            exact+=actual;tc+=1
        assert exact==num
        def otherprob(rem):
            return sum(w for x,w in bits([F(1,p-3) for p in rem]) if sum(x)<=oc)
        W0=otherprob(sel)
        for mask in product(range(2),repeat=3):
            rem=[p for p,x in zip(sel,mask) if not x]
            W=otherprob(rem)
            assert W0<=W<=W0*prod(F(p-3,p-4) for p,x in zip(sel,mask) if x)
        # Compare actual target law against independent, before and after no-collision.
        sp=[F(1,p-2) for p in sel];ep=[F(1,p-1) for p in ex]
        cs=prod(1-p*p for p in sp);ce=prod(1-p*p for p in ep)
        Pden=prod(sum(w for x,w in bits(sp) if sum(x)<=cap) for cap in (c1-l1,c2-l2))
        Pnum=prod(sum(w for x,w in bits(sp+ep) if sum(x)<=cap) for cap in (c1,c2))
        Pdn=F(0)
        for x,px in bits(sp):
            if sum(x)>c1-l1:continue
            for y,py in bits(sp):
                if sum(y)<=c2-l2 and not any(a*b for a,b in zip(x,y)):Pdn+=px*py
        assert Pdn>=Pden*cs
        pJ=prod(F(p-1,p) for p in sel)
        assert F(den,M)>=pJ*W0*Pdn/cs
        assert F(num,M)<=pJ*W0*prod(F(p-3,p-4) for p in sel)*Pnum/(cs*ce)
        cases+=1
    return dict(actual_full_CRT_period=M,actual_cases=cases,disjoint_exact_tags=tc)

def countweight():
    k=0
    for N in range(2,31):
        for r in range(1,N):
            for K in range(N-r+1):
                assert F(comb(N-K,r),comb(N,r))==prod(F(N-K-j,N-j) for j in range(r));k+=1
    e=F(1,1000000);W=1/e
    assert e*W==1 and e*W**2==1/e
    return dict(hypergeom=k,abstract_control="weight 10^6 restricted to mass 10^-6 at Z=0, ordinary rare mass is not contradiction")

print(json.dumps(dict(directed=directed(),moment_selector=hetero(),physical_CRT=physical_crt(),concentration=countweight()),sort_keys=True,indent=2))
