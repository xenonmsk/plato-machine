from itertools import combinations,combinations_with_replacement,product
from collections import Counter,defaultdict,deque
import random
rng=random.Random(7182997)
cnt=Counter()
def check(k,b):
    if not b:raise AssertionError(k)
    cnt[k]+=1
def ed(u,v):return (min(u,v),max(u,v))
def edges(V):return set(combinations(sorted(V),2))
def neigh(V,E):
    A={x:set() for x in V}
    for x,y in E:A[x].add(y);A[y].add(x)
    return A
def triples(V,E):
    A=neigh(V,E)
    return {tuple(sorted((x,y,z))) for x,y in E for z in A[x]&A[y]}
def k4free(V,E):
    A=neigh(V,E)
    return not any(ed(u,v) in E for x,y in E for u,v in combinations(A[x]&A[y],2))
def bip(V,E):
    A=neigh(V,E);col={}
    for y in V:
        if y in col:continue
        col[y]=0;todo=[y]
        for x in todo:
            for z in A[x]:
                if z not in col:col[z]=1-col[x];todo.append(z)
                elif col[z]==col[x]:return False
    return True
def core_payer(H,HE,labels,LE):
    L=set(labels);V=H|L
    F=HE|LE|{ed(v,p) for v,S in labels.items() for p in S}
    assert labels and HE and k4free(V,F)
    assert all(S&set(e) for S in labels.values() for e in HE)
    hc=triples(H,HE);lc=triples(L,LE)
    cyc=[t for t in lc if all(labels[u]&labels[v] for u,v in combinations(t,2))]
    heads={};R=set(HE);red_extra=set();tails={}
    if not hc:
        el={tuple(sorted(S)) for S in labels.values() if tuple(sorted(S)) in HE}
        if not cyc:
            if len(el)==1:first=next(iter(el))
            elif el:a=next(iter(set.intersection(*(set(e) for e in el))))
            for v,S in labels.items():
                if tuple(sorted(S)) in el:tails[v]=first[0] if len(el)==1 else next(iter(S-{a}))
            typ='TF-no-cyclic'
        elif len(HE)==1:
            a,b=next(iter(HE))
            vset={v for v,S in labels.items() if S=={a,b}}
            tails.update({v:a for v in vset})
            red_extra={ed(v,w) for v in vset for w in L-vset if a in labels[w] and ed(v,w) in LE}
            typ='single-edge-cyclic'
        else:
            assert len(HE)==2
            a=next(iter(set.intersection(*(set(e) for e in HE))))
            b,c=sorted(set.union(*(set(e) for e in HE))-{a})
            left={v for v,S in labels.items() if S=={a,b}}
            right={v for v,S in labels.items() if S=={a,c}}
            tails.update({v:a for v in left|right})
            red_extra={ed(v,w) for v in left for w in right if ed(v,w) in LE}
            typ='two-edge-cyclic'
        R|={e for e in LE if not (labels[e[0]]&labels[e[1]])}|red_extra
    else:
        abc=set(next(iter(hc)));types=set(labels.values())
        assert all(S<=abc for S in types)
        if len(types)==3:
            a,b,c=sorted(abc);R.remove(ed(a,b));heads[ed(a,b)]=a
            for v,S in labels.items():
                if S=={a,c}:tails[v]=a
                if S=={b,c}:tails[v]=b
            R|={e for e in LE if labels[e[0]]=={a,b} or labels[e[1]]=={a,b}}
            typ='three-label-triangle'
        elif len(types)==2:
            a=next(iter(set.intersection(*(set(S) for S in types))))
            b,c=sorted(abc-{a});R.remove(ed(b,c));heads[ed(b,c)]=b
            tails={v:a for v in L};R|=LE
            typ='two-label-triangle'
        else:
            a,b=sorted(next(iter(types)));R.remove(ed(a,b));heads[ed(a,b)]=a
            typ='one-label-triangle'
    for v,S in labels.items():
        for p in S:
            e=ed(v,p)
            if tails.get(v)==p:heads[e]=v
            else:R.add(e)
    check('core-red-TF',not triples(V,R))
    check('core-blue-TF',not triples(V,F-R))
    check('core-actual-colored',R<=F and set(heads)<=F-R)
    highheads=[heads[e] for e in heads if set(e)<=H]
    check('at-most-one-high-blue',len(highheads)<=1)
    if highheads:
        h=highheads[0]
        for v,p in tails.items():
            if ed(h,v) in R:check('physical-mixed-shield',h!=p and ed(h,p) in HE)
    cnt[typ]+=1
    return R,heads
def lift(H,HE,labels,LE,R,heads,cross=True):
    L=set(labels);V=H|L;F=HE|LE|{ed(v,p) for v,S in labels.items() for p in S}
    E=set(F);D=set();paired={};z=max(V)+1
    for v,S in labels.items():
        a,b=sorted(S);x,y=z,z+1;z+=2;D|={x,y};paired[v]=(x,y)
        E|={ed(v,x),ed(v,y),ed(x,y),ed(x,a),ed(y,b)}
    V|=D
    if cross:
        opts=list(edges(V)-E)
        rng.shuffle(opts)
        for u,w in opts[:min(120,len(opts))]:
            if (u in D and w in H) or (w in D and u in H) or (u in D and w in D):
                ee=E|{ed(u,w)}
                if k4free(V,ee) and not triples(D,{e for e in ee if set(e)<=D}):E=ee
    check('actual-lift-host',k4free(V,E) and not triples(D,{e for e in E if set(e)<=D}))
    T=triples(V,E);P=R|{e for e in E if set(e)<=D}
    for t in T:
        es=edges(t)
        if len(set(t)&D)==1:
            w=next(iter(set(t)&D));e=tuple(sorted(set(t)-{w}))
            if e not in R:
                check('actual-required-head',e in heads)
                P.add(ed(w,heads[e]))
    tri_edges=set.union(*(edges(t) for t in T)) if T else set()
    P|=E-tri_edges
    check('actual-payer-TF',P<=E and not triples(V,P))
    check('actual-pays-every-triangle',all(edges(t)&P for t in T))
    cnt['actual-triangles']+=len(T)
    return E,V,D,paired
# Exhaustive arbitrary 4-site high graphs, 1..4 actual labels with repetitions (sorted up to renaming),
# every low graph on the labelled sites, rejecting actual K4.
H=set(range(4));he=sorted(edges(H));labelset=[frozenset(e) for e in he]
sample=[]
for hmask in range(1,1<<len(he)):
    HE={e for i,e in enumerate(he) if hmask>>i&1}
    if not k4free(H,HE):continue
    elig=[S for S in labelset if all(S&set(e) for e in HE)]
    for l in range(1,5):
        L=set(range(4,4+l));le=sorted(edges(L));V=H|L
        for seq in combinations_with_replacement(range(len(elig)),l):
            labels={4+i:elig[k] for i,k in enumerate(seq)}
            spokes={ed(v,p) for v,S in labels.items() for p in S}
            for em in range(1<<len(le)):
                LE={e for i,e in enumerate(le) if em>>i&1}
                F=HE|LE|spokes
                if not k4free(V,F):continue
                R,heads=core_payer(H,HE,labels,LE)
                cnt['exhaustive-core-config']+=1
                if rng.randrange(719)==0:sample.append((H,HE,labels,LE,R,heads))
for H,HE,Lb,LE,R,heads in sample:lift(H,HE,Lb,LE,R,heads)
# Larger independently sampled high graphs with true 2-covers, random labels and low graphs
for trial in range(200):
    h=rng.randrange(5,9);H=set(range(h));allHE=edges(H)
    proposed=[frozenset(x) for x in rng.sample(sorted(allHE),rng.randrange(1,4))]
    elig=[e for e in sorted(allHE) if all(S&set(e) for S in proposed)]
    if not elig:continue
    HE={e for e in elig if rng.random()<.7}
    if not HE or not k4free(H,HE):continue
    allLb=[frozenset(e) for e in sorted(allHE) if all(set(e)&set(f) for f in HE)]
    l=rng.randrange(2,11);labels={h+i:rng.choice(allLb) for i in range(l)}
    L=set(labels);V=H|L;F=HE|{ed(v,p) for v,S in labels.items() for p in S};LE=set()
    ll=list(edges(L));rng.shuffle(ll)
    for e in ll:
        if rng.random()<.55 and k4free(V,F|{e}):F.add(e);LE.add(e)
    R,heads=core_payer(H,HE,labels,LE)
    lift(H,HE,labels,LE,R,heads);cnt['random-physical-hosts']+=1
# Exact high-independent cyclic / diamond components with random same-label external links
def build(T,D):
    H=set(range(3));L={};LE=set();members=[];z=3
    for i in range(T):
        v,w,u=z,z+1,z+2;z+=3
        L.update({v:frozenset((0,1)),w:frozenset((0,2)),u:frozenset((1,2))});LE|=edges((v,w,u));members.append((v,w,u))
    for i in range(D):
        v,w,u,j=z,z+1,z+2,z+3;z+=4
        L.update({v:frozenset((0,1)),w:frozenset((0,2)),u:frozenset((1,2)),j:frozenset((1,2))})
        LE|=edges((v,w,u))|edges((v,w,j));members.append((v,w,u,j))
    return H,L,LE,members
def solve_groups(groups,conflict):
    def go(ind,chosen):
        if not ind:return chosen
        g=min(ind,key=lambda i:sum(not(conflict[o]&chosen) for o in groups[i]))
        for o in groups[g]:
            if not (conflict[o]&chosen):
                r=go(ind-{g},chosen|{o})
                if r is not None:return r
        return None
    return go(set(range(len(groups))),set())
def check_empty(H,Lb,LE,blocks):
    L=set(Lb);A=neigh(L,LE)
    U=H|L;F=LE|{ed(v,p) for v,S in Lb.items() for p in S}
    check('empty-host-core-K4-free',k4free(U,F))
    check('empty-degree-cap',all(len(A[v])<=4 for v in L))
    check('empty-two-support',all(len(Lb[u]&Lb[v])+len(A[u]&A[v])>=2 for u,v in LE))
    for v,S in Lb.items():
        check('empty-each-high-supported',all(any(p in Lb[u] for u in A[v]) for p in S))
        a,b=sorted(S);x,y=-1,-2
        Vv=A[v]|{a,b,x,y};Ev={e for e in F if set(e)<=Vv}|{ed(a,x),ed(x,y),ed(y,b)}
        check('actual-link-nonbip',not bip(Vv,Ev))
    T=triples(L,LE);cyc=[t for t in T if all(Lb[x]&Lb[y] for x,y in combinations(t,2))]
    assert not any(all(not(Lb[x]&Lb[y]) for x,y in combinations(t,2)) for t in T)
    # recover components of cyclic triangles by shared physical vertices
    graph=neigh(range(len(cyc)),{(i,j) for i,j in combinations(range(len(cyc)),2) if set(cyc[i])&set(cyc[j])})
    unseen=set(graph);groups=[];transform={}
    while unseen:
        a=min(unseen);todo=[a];unseen.remove(a)
        for x in todo:
            for y in graph[x]&unseen:unseen.remove(y);todo.append(y)
        check('exact-cyclic-block-size',len(todo) in (1,2))
        common=set.intersection(*(set(cyc[x]) for x in todo));opts=[]
        for u,v in combinations(sorted(common),2):
            h=next(iter(Lb[u]&Lb[v]))
            for o in [(u,h),(v,h)]:opts.append(o);transform[o]=ed(u,v)
        check('physical-option-count',len(opts)==(6 if len(todo)==1 else 2));groups.append(opts)
    gid={o:i for i,G in enumerate(groups) for o in G};co=defaultdict(set)
    for a,b in combinations(gid,2):
        if gid[a]!=gid[b] and a[1]==b[1] and ed(a[0],b[0]) in LE:co[a].add(b);co[b].add(a)
    for o,i in gid.items():check('actual-option-degree',len(co[o])<=(2 if len(groups[i])==6 else 1))
    # For each true binary-component, brute all choices. Compare exact port masks to path formula,
    # including both ports attached to same triangle option; retain actual multiple edges.
    dd={i for i,G in enumerate(groups) if len(G)==2};unseen=set(dd)
    while unseen:
        i=min(unseen);todo=[i];unseen.remove(i)
        for j in todo:
            nbr={gid[u] for o in groups[j] for u in co[o]}&unseen
            for r in nbr:unseen.remove(r);todo.append(r)
        dopts={o for j in todo for o in groups[j]}
        inside=sum(len(co[o]&dopts) for o in dopts)//2
        ports=[(o,p) for o in dopts for p in co[o]-dopts]
        check('binary-path-or-cycle',inside in (len(todo)-1,len(todo)) and len(ports)<=2)
        for mask in range(1<<len(ports)):
            banned={ports[j][0] for j in range(len(ports)) if mask>>j&1}
            possible=any(not(set(s)&banned) and all(not(co[o]&set(s)) for o in s) for s in product(*(groups[j] for j in todo)))
            check('exact-binary-port-law',possible==(len(banned)<2))
        if len(ports)==2 and ports[0][1]==ports[1][1]:
            o=ports[0][1];alt=next(x for x in groups[gid[o]] if x[0]==o[0] and x!=o)
            check('physical-loop-escape',not co[alt]);cnt['loops']+=1
        if inside==len(todo):cnt['binary-cycles']+=1
    chosen=solve_groups(groups,co);check('global-compatible-exact-choices',chosen is not None)
    R={e for e in LE if not(Lb[e[0]]&Lb[e[1]])}|{transform[o] for o in chosen};heads={}
    for v,S in Lb.items():
        for p in S:
            if (v,p) in chosen:heads[ed(v,p)]=v
            else:R.add(ed(v,p))
    check('empty-core-TF-two-colors',not triples(U,R) and not triples(U,F-R))
    lift(H,set(),Lb,LE,R,heads,False)
    cnt['actual-empty-fixture']+=1
def match(seq,LE,block):
    seq=list(seq)
    if not seq:return True
    x=seq.pop();cand=[y for y in seq if block[y]!=block[x]];rng.shuffle(cand)
    for y in cand:
        if match([z for z in seq if z!=y],LE,block):
            LE.add(ed(x,y));return True
    return False
for i in range(50):
    T=2*rng.randrange(2,7);D=2*rng.randrange(0,5)
    H,Lb,LE,blocks=build(T,D);block={v:i for i,B in enumerate(blocks) for v in B}
    if all(match([v for v,S in Lb.items() if S==pair],LE,block) for pair in set(Lb.values())):
        check_empty(H,Lb,LE,blocks)
# One literal same-option loop, two distinct endpoints, and binary parallel cycle
for typ in ('loop','distinct','cycle'):
    T=4 if typ!='cycle' else 0;D=2
    H,Lb,LE,blocks=build(T,D);block={v:i for i,B in enumerate(blocks) for v in B}
    x,y,u,v=blocks[-2];a,b,c,d=blocks[-1]
    LE.add(ed(y,b))
    used={y,b}
    if typ=='cycle':LE.add(ed(x,a));used|={x,a}
    elif typ=='loop':
        t=blocks[0][0];LE|={ed(x,t),ed(a,t)};used|={x,a,t}
        xtra=[B[0] for B in blocks[1:T]];assert len(xtra)==3
        LE|={ed(xtra[0],xtra[1]),ed(xtra[1],xtra[2])};used|=set(xtra)
    else:
        t,s=blocks[0][0],blocks[1][0];LE|={ed(x,t),ed(a,s)};used|={x,a,t,s}
    for pair in set(Lb.values()):
        assert match([v for v,S in Lb.items() if S==pair and v not in used],LE,block)
    check_empty(H,Lb,LE,blocks)
# Construct disjoint-label octahedron physical core and alternate matched labels, no bounded root assertion.
for trial in range(12):
    H=set(range(6));L=set(range(6,12))
    nonedges={(6,7),(8,9),(10,11)}
    LL=edges(L)-nonedges
    same=[(6,8),(7,10),(9,11)];rng.shuffle(same)
    Lb={}
    for i,(u,v) in enumerate(same):Lb[u]=Lb[v]=frozenset((2*i,2*i+1))
    blue=set(same);residue=[t for t in triples(L,LL) if not(edges(t)&blue)]
    check('octahedron-two-uncovered',len(residue)==2 and not(set(residue[0])&set(residue[1])))
    blue|={rng.choice(sorted(edges(t))) for t in residue};R=(LL-blue)|{ed(v,p) for v,S in Lb.items() for p in S}
    lift(H,set(),Lb,LL,R,{},False)
# Scope adverse: spare labels not logically forced in arbitrary raw graph.
H={0,1};L={2};D={3,4};E={(2,3),(2,4),(3,4),(1,2),(1,4)}
A=neigh(H|L|D,E);check('missing-exclusive-actual-unique-triangle',A[2]&A[3]=={4})
# In abstract mixed group system all six big options each blocked by its own binary group. Physical alternate absent.
G=[[(0,i) for i in range(6)]]+ [[(i+1,0),(i+1,1)] for i in range(6)];co=defaultdict(set)
for i in range(6):
    for o in G[i+1]:co[(0,i)].add(o);co[o].add((0,i))
check('mixed-option-adverse',solve_groups(G,co) is None)
print(sorted(cnt.items()))
