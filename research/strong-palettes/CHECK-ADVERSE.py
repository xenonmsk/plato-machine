from itertools import combinations as C, permutations as P, product
from random import Random
r=Random(1705)
def e(u,v):return tuple(sorted((u,v)))
def adj(v,E):return {b if a==v else a for a,b in E if v in (a,b)}
def tris(V,E):return [set(t) for t in C(sorted(V),3) if all(e(*x) in E for x in C(t,2))]
def owners(V,G):
    out=[]
    for n in range(2,len(V)+1):
        for Q0 in C(sorted(V),n):
            Q=set(Q0)
            if all(e(*p) in G for p in C(Q,2)) and not any(Q<=adj(w,G) for w in V-Q):out.append(frozenset(Q))
    return out
def make_red(CV,DV,G,F,H,OS):
    B={e(p,h) for h,p in H.items()};J=(F-B)|{x for x in G if set(x)<=DV}
    for Q in OS:
        if len(Q)==2:J.add(tuple(sorted(Q)))
        if len(Q)==3 and len(Q&CV)==2:
            x,y=sorted(Q&CV);w=next(iter(Q&DV))
            if e(x,y) in B:J.add(e(y if H.get(y)==x else x,w))
    return J
def valid(H,F,V):
    B={e(p,h) for h,p in H.items()}
    return len(H)==len(B) and not tris(V,B) and not tris(V,F-B) and all(y not in H or z not in H or e(H[y],z) in F or e(H[z],y) in F for y,z in F-B)
def saturate():
    CV=set(range(9));D={9,10,11};T=[set(range(i,i+3)) for i in [0,3,6]]
    F=set.union(*[{e(*p) for p in C(t,2)} for t in T])|{(1,3),(1,6)}
    G=F|{(u,w) for w,N in [(9,[0,1,3,4,6,7]),(10,[0,1,3,5,6,8]),(11,[0,1,2,3,4])] for u in N}
    OS=owners(CV|D,G);W=lambda p:{w for w in D if frozenset((*p,w)) in OS}
    assert W((0,1))=={9,10};assert 11 in adj(0,G)&adj(1,G) and 11 not in W((0,1))
    conflicts=[(p,h) for t in T[1:] for p,h in P(t,2) if e(1,h) in F and W((0,1))&W((p,h))]
    assert set(conflicts)=={(4,3),(5,3),(7,6),(8,6)}
    assert len({next(iter(W((0,1))&W(q))) for q in conflicts})==2
    print('PHYSICAL_SATURATION',len(conflicts),sorted(W((0,1))),'false common exterior 11 rejected')
def side(base):
    return ({e(base+i,base+j) for i in range(3) for j in range(3,6)}-{(base,base+3)})|{(base,base+6),(base+3,base+6)}
def nonstrong_pays():
    H=set().union(*(side(1+7*j)|{(0,7+7*j)} for j in range(3)));E=sorted(H);V=set(range(len(E)))
    L={(i,j) for i,j in C(V,2) if set(E[i])&set(E[j])};T=tris(V,L)
    assert len(T)==22 and all(sum(set(x)<=t for t in T)==1 for x in L)
    assert all(not any(t<=adj(w,L) for w in V-t) for t in T)
    J={tuple(sorted(t)[:2]) for t in T}
    assert not tris(V,J) and all(any(set(p)<=t for p in J) for t in T)
    print('BRIDGE_ADVERSE_ACTUAL_PAYER',len(V),len(L),len(T),len(J))
def multi():
    tests=bad=0;cv=set(range(11));d={11,12,13}
    B=[set(range(4)),set(range(4,8)),set(range(8,11))]
    F0=set.union(*[{e(*p) for p in C(t,2)} for t in B])-{(6,7)}
    fam=[]
    # all oriented perfect matchings of K4, all orientations of shared diamond edge, triangle edge orientations
    for i,t in enumerate(B):
        E={p for p in F0 if set(p)<=t};a=[]
        for k in (1,2):
            for es in C(E,k):
                for bs in product([0,1],repeat=k):
                    h={}
                    for (x,y),b in zip(es,bs):
                        if b:x,y=y,x
                        h[y]=x
                    if len(h)==k and valid(h,E,t):a.append(h)
        fam.append(a)
    for _ in range(35):
        F=set(F0);cross=[(u,v) for u,v in C(cv,2) if not any({u,v}<=t for t in B)];r.shuffle(cross)
        for u,v in cross:
            if not adj(u,F)&adj(v,F) and r.random()<.28:F.add(e(u,v))
        G=F|{(u,w) for u in cv for w in d if r.random()<.52}|{(11,12),(12,13)}
        OS=owners(cv|d,G);W=lambda p:{w for w in d if frozenset((*p,w)) in OS}
        for c in range(180):
            p=[r.choice(f) for f in fam];h={k:v for z in p for k,v in z.items()}
            J=make_red(cv,d,G,F,h,OS)
            assert all(any(e(*p) in J for p in C(Q,2)) for Q in OS)
            actual=bool(tris(cv|d,J))
            test=any(e(y,z) in F and W(e(x,y))&W(e(q,z)) for A,D in C(p,2) for y,x in A.items() for z,q in D.items())
            assert actual==test
            tests+=1;bad+=actual
    print('GENERAL_COMPONENT_GLUE',list(map(len,fam)),tests,bad)
saturate();nonstrong_pays();multi()
