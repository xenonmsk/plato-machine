#!/usr/bin/env python3
"""Independent literal hierarchical computation using recursive single-edge
defect propagation and recursive state relation for adaptive carries."""
from array import array
from math import isqrt,prod,gcd
from functools import lru_cache
from collections import Counter
from itertools import combinations
import json
L=1000000
sp=array('I',range(L+1))
for p in range(2,isqrt(L)+1):
    if sp[p]==p:
        for i in range(p*p,L+1,p):
            if sp[i]==i:sp[i]=p
lp=array('I',[0])*(L+1);lp[1]=1
for n in range(2,L+1):lp[n]=max(sp[n],lp[n//sp[n]])
@lru_cache(maxsize=200000)
def P(x):
    assert x>0
    if x<=L:return lp[x]
    z=x;res=1
    d=2
    while d*d<=z:
        while z%d==0:res=d;z//=d
        d=3 if d==2 else d+2
    return max(res,z)
def T(n):return n+1+n//P(n)
def proj(n):
    assert n>0 and n%2==1
    u=(n+2)//3
    return u+(u%2==0)
def powerproj(n,k):
    d=3**k;u=(n+d-1)//d
    return u+(u%2==0)
@lru_cache(maxsize=400000)
def hit(a,b):
    if a>b:return (),False
    out=[a]
    while a<b:
        a=T(a);out.append(a)
    return tuple(out),a==b
@lru_cache(None)
def depth(n):
    y=T(n);u,v=proj(n),proj(y)
    assert u<=v
    path,ok=hit(u,v)
    if not ok:return 1,(n,y,path)
    # Exact concatenation ancestry: earliest failure is one plus the least
    # positive descendant edge failure, or 0 if all exact lower edges succeed.
    best=[]
    for w in path[:-1]:
        assert w<n or n==1  # strict decrease at every nonempty lower edge
        d,why=depth(w)
        if d:best.append((d,why))
    if not best:return 0,None
    d,why=min(best,key=lambda x:x[0])
    return d+1,why
def choices(n):
    u=proj(n)
    if n%3==2 and P(n)<n:return (u-2,u)
    return (u,)
@lru_cache(None)
def startvectors(n,k):
    if k==0:return ((n,),)
    return tuple((n,)+v for a in choices(n) for v in startvectors(a,k-1))
@lru_cache(None)
def extend(vec):
    n=vec[0];y=T(n)
    if len(vec)==1:return frozenset({(y,)})
    out=set()
    # Independently propagate the recursively defined lower-edge relations,
    # rather than author's whole-path membership oracle.
    for a in choices(y):
        path,ok=hit(vec[1],a)
        if not ok:continue
        poss={vec[1:]}
        for w in path[:-1]:
            assert all(t[0]==w for t in poss)
            poss=set().union(*(extend(t) for t in poss)) if poss else set()
            if not poss:break
        assert all(t[0]==a for t in poss)
        out|={(y,)+t for t in poss}
    return frozenset(out)
def K_for(s):
    k=0;q=1
    while q*3<=s:q*=3;k+=1
    assert k>=2 and q<=s<q*3
    return k if s<=25*3**(k-2) else k+1
def forced(s):
    k=K_for(s);limit=3**(k+1);u=s;j=0
    assert powerproj(s,k)<=3 and powerproj(s,k-2)<=25
    while u<=limit:
        d,w=depth(u)
        if d:return (u,s,d,limit,k,j)
        u=T(u);j+=1
    raise AssertionError((s,k,limit))
def adaptive(s):
    k=K_for(s);limit=4*3**k;u=s;j=0
    D=set(startvectors(s,k))
    assert all(v[-1]<=3 and v[-3]<=25 for v in D)
    while u<=limit:
        E=set().union(*(extend(v) for v in D))
        if not E:return (u,k,limit,j,sorted({v[1] for v in D}))
        u=T(u);j+=1;D=E
    raise AssertionError((s,k,limit))
h=Counter();depths=Counter();examples={};nest={};good=[]
price=0;contract=0;totalcontract=0;lift=0;delay=0
for n in range(1,200001,2):
    y=T(n);u=proj(n);v=proj(y);p=P(n);m=n//p
    assert u<=v and 0<=3*u-n<=4 and 0<=3*v-y<=4
    for k in range(1,5):assert powerproj(n,k)==proj(powerproj(n,k-1))
    path,ok=hit(u,v)
    if n>=9 and n%3==0:
        assert P(u)==p and T(u)==v and path==(u,v) and u//P(u)*3==m
        h['portal direct']+=1
    elif n>3 and p==n:
        assert u==v;h['prime collapse']+=1
    elif n>3 and n%3!=0:
        assert p>=5 and m>=5
        e=3*u-n;e2=3*v-y;num=p*(1+e2-e)-e
        assert -3*p<num<p and 3*p*v==3*(p+1)*u+num
        if ok:
            h['nonportal composite carry']+=1
            q=[P(w) for w in path[:-1]]
            assert q and all(z>p for z in q)
            assert 3*sum(w//P(w) for w in path[:-1])<=m-2
            totalcontract+=1
            contract+=len(q)
            j=len(q)
            if j<=7:
                assert u<=4*(j+1)*(4*j+1)**(2**j-1)*p**(2**j)
                price+=1
        else:h['nonportal composite first fail']+=1
    else:h['small other']+=1
    if ok:
        for w in path[:-1]:
            if P(w)==3:assert n==3*w and path==(w,T(w));lift+=1
    d,why=depth(n)
    if d:
        assert m>=5*3**(d-1)
        h['F']+=1;depths[d]+=1
        examples.setdefault(d,(n,y,m,why))
        if not ok:assert d==1
        else:
            assert d>=2
            if n%3: nest.setdefault(d,(n,y,m,path,why))
    else:
        h['good all depths']+=1
        if n>3 and n%3 and p!=n and len(good)<5:good.append((n,y,m,path))
    if n>=5:assert depth(3*n)[0]==(d+1 if d else 0);delay+=1
    if n>=9 and p==3:assert not d
    if p>3:
        z=m
        while z%3==0:z//=3
        if z==1:assert not d
ap=[]
for p in range(23,50000,18):
    if P(p)==p:
        n=5*p;u,v=proj(n),proj(T(n))
        assert u%3==0 and u>3 and v-u==2 and depth(n)[0]==1
        ap.append((n,p,u,v,T(u)))
forced_hist=Counter();maxr=None;fcount=0
for s in range(9,50000,2):
    u,s,d,lim,k,j=forced(s)
    assert s<=u<=lim and 25*lim<=81*s
    forced_hist[d]+=1;fcount+=1
    if maxr is None or u*maxr[1]>maxr[0]*s:maxr=(u,s,d,lim,k,j)
ray=[1]
while ray[-1]<100000:ray.append(T(ray[-1]))
R=set(ray)
def meet(n):
    path=[n]
    while n<=ray[-1] and n not in R:
        n=T(n);path.append(n)
    return path if n in R else None
for n in range(1,37,2):assert meet(n)
adverse=[]
for d,(n,y,m,why) in sorted(examples.items()):
    a,b=meet(n),meet(proj(n))
    if a and b:adverse.append((d,n,a[-1],len(a)-1,proj(n),b[-1],len(b)-1,why))
f=[v for v in ray if v<50000 and depth(v)[0]]
blocked=[];consecutive=[]
for v,w in zip(f,f[1:]):
    path,ok=hit(3*v,3*w)
    if not ok:
        blocked.append((v,w,3*v,3*w,path[-1],len(path)-1))
        if T(v)==w:
            assert P(3*w-2)<3*w-2
            consecutive.append((v,w,3*w-2,P(3*w-2),path))
orphan=[]
for k,fs in [(23,[47,1001523179]),(29,[59,28537,20381027]),(31,[683,102673,4404047])]:
    assert prod(fs)==(3**k-1)//2 and all(P(p)==p for p in fs)
    facts=[]
    for size in range(1,len(fs)+1):
        for sub in combinations(fs,size):
            d=prod(sub);p=2*d-1
            # Find a small explicit nontrivial divisor; if prime candidate,
            # check it is not largest in actual predecessor. Named31 all composite.
            test=next((q for q in range(2,isqrt(p)+1) if p%q==0),None) if p<10**8 else next((q for q in range(2,100000) if p%q==0),None)
            if test is None:
                assert P((3**k-1)//(2*d))>p or P(p)<p
            facts.append((p,test))
    orphan.append((k,fs,facts))
lowlifts=[]
for w in (3,9):
    found=[]
    for n in range(1,3*w+3,2):
        for a in choices(n):
            for b in choices(T(n)):
                if a>w or b<T(w):continue
                path,ok=hit(a,b)
                if ok and w in path[:-1]:found.append((n,T(n),a,b,path))
    assert found==[(3*w,T(3*w),w,T(w),(w,T(w)))]
    lowlifts.extend(found)
rescues=[]
for p in range(73,50000,126):
    if P(p)!=p:continue
    n=5*p;u=proj(n);y=T(n)
    assert P(y)<y and y%7==0 and depth(n)[0]==1 and u%3==0 and u>3 and proj(y)==u+2
    vecs=[v for v in startvectors(n,4) if v[1]==u]
    for v in vecs:assert (y,)+v[1:] in extend(v)
    rescues.append((p,n,y,u,proj(y),T(u)))
acount=0;shift=0;amax=None
for s in range(9,2000,2):
    u,k,lim,j,U=adaptive(s)
    assert s<=u<=lim and 25*lim<=108*s and U
    acount+=1;shift+=bool(depth(s)[0] and u!=s)
    if amax is None or u*amax[1]>amax[0]*s:amax=(u,s,k,lim,j,U)
print(json.dumps(dict(counts=h,depths=depths,examples=examples,nested=nest,good=good,contract_rows=contract,whole_contractions=totalcontract,price=price,tag3lift=lift,delay=delay,ap_count=len(ap),ap_first=ap[:4],forced_count=fcount,forced_hist=forced_hist,max_forced=maxr,rooted_adverse=adverse,blocking_pairs=len(f)-1,blocked=len(blocked),block_first=blocked[:8],consecutive_first=consecutive[:8],orphan=orphan,lowlifts=lowlifts,rescue_count=len(rescues),rescue_first=rescues[:4],adaptive_count=acount,adaptive_shift=shift,adaptive_max=amax,named_adaptive=adaptive(365)),sort_keys=True))
