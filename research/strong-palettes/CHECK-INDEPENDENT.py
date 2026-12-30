from itertools import combinations as C, permutations as P, product
from random import Random
from collections import Counter
from functools import lru_cache
r=Random(705)
def e(u,v):return tuple(sorted((u,v)))
def tris(V,E):return [t for t in C(sorted(V),3) if all(e(*x) in E for x in C(t,2))]
def adj(v,E):return {b if a==v else a for a,b in E if v in (a,b)}
def strong(V,E):
    # independent search through RED, blue-left, blue-right states
    V=tuple(sorted(V));E=set(E);T=tris(V,E)
    ee=sorted(E,key=lambda x:-sum(set(x)<=set(t) for t in T))
    ind={x:i for i,x in enumerate(ee)}
    mask=[sum(1<<ind[e(*z)] for z in C(t,2)) for t in T]
    n=len(ee)
    def dfs(i,red,blue,head):
        if any((red&m)==m or (blue&m)==m for m in mask):return None
        for j,(u,v) in enumerate(ee[:i]):
            if (red>>j)&1 and u in head and v in head and e(head[u],v) not in E and e(head[v],u) not in E:return None
        if i==n:return dict(head)
        u,v=ee[i]
        res=dfs(i+1,red|(1<<i),blue,head)
        if res is not None:return res
        for a,b in [(u,v),(v,u)]:
            if b not in head:
                head[b]=a
                res=dfs(i+1,red,blue|(1<<i),head)
                del head[b]
                if res is not None:return res
        return None
    return dfs(0,0,0,{})
def cover(n,k):
    E=list(C(range(n),2));idx={x:i for i,x in enumerate(E)}
    ms=[[1<<idx[e(p[u],p[v])] for u,v in E] for p in P(range(n))]
    visited=set();bad=[];orbits=0;good=0
    for m in range(1<<len(E)):
        if m in visited:continue
        ones=[i for i in range(len(E)) if (m>>i)&1]
        images={sum(p[i] for i in ones) for p in ms}
        visited.update(images);orbits+=1
        g={E[i] for i in ones}
        if strong(range(n),g) is None:bad.append((len(g),len(images)))
        else:good+=len(images)
    assert len(visited)==1<<len(E)
    assert sorted(bad)==([(14,15),(15,1)] if n==6 else [])
    print('ORBIT_STRONG',n,orbits,good,bad,flush=True)
for n in range(1,7):cover(n,0)
def source_choice(V,E):
    K=[v for v in V if len(adj(v,E))==3]
    for out in product(*[sorted(adj(v,E)) for v in K]):
        if len(set(out))<len(out):continue
        sel=set(zip(K,out))
        if any((b,a) in sel for a,b in sel):continue
        return sel
    return None
def line(V,E):
    v=tuple(sorted(E));F={(i,j) for i,j in C(range(len(v)),2) if set(v[i])&set(v[j])}
    return tuple(range(len(v))),F
def mkowners(V,G):
    V=sorted(V);out=[]
    for n in range(2,len(V)+1):
        for Q in C(V,n):
            if all(e(*p) in G for p in C(Q,2)) and not any(set(Q)<=adj(w,G) for w in set(V)-set(Q)):
                out.append(frozenset(Q))
    return out
def paid(V,G,E):
    return not tris(V,E) and all(any(e(*p) in E for p in C(Q,2)) for Q in mkowners(V,G))
def make_red(CV,DV,G,F,H,OS):
    B={e(p,h) for h,p in H.items()}
    J=(F-B)|{x for x in G if set(x)<=DV}
    for Q in OS:
        if len(Q)==2:J.add(tuple(sorted(Q)))
        if len(Q)==3 and len(Q&CV)==2:
            x,y=sorted(Q&CV);w=next(iter(Q&DV))
            if e(x,y) in B:
                h=y if H.get(y)==x else x
                J.add(e(h,w))
    return J
def test_sources():
    checked=good=0
    for n in range(1,7):
        ee=list(C(range(n),2));V=tuple(range(n));seen=set();maps=[[e(p[a],p[b]) for a,b in ee] for p in P(V)];ix={x:i for i,x in enumerate(ee)}
        for m in range(1<<len(ee)):
            if m in seen:continue
            ii=[i for i in range(len(ee)) if m>>i&1]
            E={ee[i] for i in ii}
            seen.update(sum(1<<ix[p[i]] for i in ii) for p in maps)
            if max((len(adj(v,E)) for v in V),default=0)>3 or tris(V,E):continue
            L,F=line(V,E);s=source_choice(V,E);h=strong(L,F);assert (s is None)==(h is None)
            checked+=1;good+=h is not None
    print('SOURCE_ORBITS',checked,good,flush=True)
def matching(V,E):
    @lru_cache(None)
    def f(S):
        if not S:return True
        u=min(S)
        return any(f(S-{u,w}) for w in adj(u,E)&S)
    return f(frozenset(V))
def side(base):
    E={e(base+i,base+j) for i in range(3) for j in range(3,6)}-{(base,base+3)}
    E.update({(base,base+6),(base+3,base+6)})
    return E
def bridge_controls():
    E=side(0)|side(7)|{(6,13)}
    V=range(14);assert all(len(adj(v,E))==3 for v in V) and not tris(V,E)
    assert matching(V,E)
    E=set().union(*(side(1+7*j)|{(0,7+7*j)} for j in range(3)))
    V=range(22);assert all(len(adj(v,E))==3 for v in V) and not tris(V,E)
    assert not matching(V,E)
    print('BRIDGED_CUBIC',14,'yes',22,'no',flush=True)
def exterior_controls():
    counts=Counter()
    for _ in range(220):
        C0=set(range(r.randrange(2,7)));E0={p for p in C(sorted(C0),2) if r.random()<.54};H=strong(C0,E0)
        if H is None:continue
        D=set(range(len(C0),len(C0)+5))
        G=E0|{(u,v) for u in C0 for v in D if r.random()<.55}|{e(u,v) for u in sorted(D)[:2] for v in sorted(D)[2:] if r.random()<.5}
        OS=mkowners(C0|D,G);J=make_red(C0,D,G,E0,H,OS);assert not tris(C0|D,J)
        assert all(any(e(*p) in J for p in C(Q,2)) for Q in OS)
        for Q in OS:counts[(len(Q&C0),len(Q&D))]+=1
    print('PHYSICAL_OWNER_TYPES',sorted(counts.items()),flush=True)
def coholder_controls():
    collisions=0;cases=0;saturated=0
    for _ in range(48):
        Cs=[set(range(i,i+3)) for i in (0,3,6)];CV=set.union(*Cs);F=set.union(*[{e(*x) for x in C(sorted(T),2)} for T in Cs])
        cand=[p for p in C(sorted(CV),2) if p[0]//3!=p[1]//3];r.shuffle(cand)
        for u,v in cand:
            if len(adj(u,F))<4 and len(adj(v,F))<4 and not adj(u,F)&adj(v,F) and r.random()<.55:F.add((u,v))
        D=set(range(9,13))
        G=F|{(u,w) for u in CV for w in D if r.random()<.6}|{(9,11),(10,12)}
        OS=mkowners(CV|D,G)
        W={e(*p):{w for w in D if frozenset((*p,w)) in OS} for T in Cs for p in C(sorted(T),2)}
        Opt=[list(P(T,2)) for T in Cs]
        for c in product(*Opt):
            H={h:p for p,h in c}
            J=make_red(CV,D,G,F,H,OS)
            assert all(any(e(*p) in J for p in C(Q,2)) for Q in OS)
            actual=bool(tris(CV|D,J))
            test=any(e(h,k) in F and W[e(p,h)]&W[e(q,k)] for (p,h),(q,k) in C(c,2))
            assert actual==test
            collisions+=actual;cases+=1
        for i,A in enumerate(Opt):
            for p,h in A:
                N=[(q,k) for j,B in enumerate(Opt) if i!=j for q,k in B if e(h,k) in F and W[e(p,h)]&W[e(q,k)]]
                assert len(N)<=4
                if len(N)==4:
                    saturated+=1;assert len(W[e(p,h)])>=2
    print('COHOLDER_EXACT',cases,collisions,'saturated',saturated,flush=True)
test_sources();bridge_controls();exterior_controls();coholder_controls()
