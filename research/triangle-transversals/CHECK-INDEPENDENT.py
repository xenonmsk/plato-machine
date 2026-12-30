from itertools import combinations, permutations, product
from collections import Counter
import random

def geom(n):
    E=list(combinations(range(n),2)); B=[[0]*n for _ in range(n)]
    for i,(u,v) in enumerate(E):B[u][v]=B[v][u]=1<<i
    def clique(s):return sum(B[u][v] for u,v in combinations(s,2))
    ts=[clique(s) for s in combinations(range(n),3)]
    return E,B,clique,ts

def grow_representatives(previous,n):
    # Independent exhaustive canonical construction: all single-vertex
    # extensions of prior representative set, ALL n! permutations,
    # no orbit BFS or adjacency transposition path.
    E,B,clique,ts=geom(n)
    oldE=geom(n-1)[0]
    perms=[tuple(B[p[u]][p[v]] for u,v in E) for p in permutations(range(n))]
    seen=bytearray(1<<len(E)); out=[]
    for parent,_ in previous:
        old=sum(B[u][v] for j,(u,v) in enumerate(oldE) if parent>>j&1)
        for nb in range(1<<(n-1)):
            F=old+sum(B[u][n-1] for u in range(n-1) if nb>>u&1)
            if seen[F]:continue
            bits=[j for j in range(len(E)) if F>>j&1]
            orb=set(sum(mp[j] for j in bits) for mp in perms)
            assert all(not seen[y] for y in orb)
            for y in orb:seen[y]=1
            out.append((min(orb),len(orb)))
    assert all(seen)
    return sorted(out)

def inactive_universal_pairs(F,n,B):
    us=[v for v in range(n) if all(u==v or F&B[v][u] for u in range(n))]
    return sum(B[u][v] for u,v in combinations(us,2))

def colorings(F,A,n,paymax,E,B,triangles):
    # Joint NAE clause propagation on triangle edges, ordered by
    # number of clauses; red/blue not cardinality-sorted author sweep.
    tr=[t for t in triangles if t&F==t]
    idx=[j for j in range(len(E)) if F>>j&1]
    idx.sort(key=lambda j:sum(bool(t>>j&1) for t in tr),reverse=True)
    redcl={j:[t for t in tr if t>>j&1] for j in idx}
    def recurse(i,bl,re,used):
        if i==len(idx):yield bl;return
        j=idx[i];b=1<<j
        if not any(t&(re|b)==t for t in redcl[j]):
            yield from recurse(i+1,bl,re|b,used)
        d=int(bool(b&A))
        if used+d<=paymax and not any(t&(bl|b)==t for t in redcl[j]):
            yield from recurse(i+1,bl|b,re,used+d)
    yield from recurse(0,0,0,0)

def assignments(F,BL,A,n,E,B,rep):
    # Independent brute head bits for each blue eligible edge.
    D=[(u,v) for j,(u,v) in enumerate(E) if BL&A&(1<<j)]
    RED=F^BL
    for bits in range(1<<len(D)):
        heads=[[] for _ in range(n)]
        for j,(u,v) in enumerate(D):
            if bits>>j&1:heads[u].append(v)
            else:heads[v].append(u)
        counts=[len(x) for x in heads]
        if rep:
            if max(counts,default=0)!=2 or counts.count(2)!=1:continue
            y=counts.index(2);wk=(y,*sorted(heads[y]))
        else:
            if any(k>1 for k in counts):continue
            wk=None
        if any(RED&B[y][z] and not(F&B[x][z] or F&B[q][y])
            for y,z in combinations(range(n),2) for x in heads[y] for q in heads[z]):continue
        yield heads,wk

def palette(F,n,A=None,rep=False):
    E,B,clique,triangles=geom(n)
    if A is None:A=F&~inactive_universal_pairs(F,n,B)
    for BL in colorings(F,A,n,n+int(rep),E,B,triangles):
        for hs,wk in assignments(F,BL,A,n,E,B,rep):
            # Literal independent certificate validation, no inherited solver.
            assert BL&~F==0
            assert not any(t&BL==t or t&(F^BL)==t for t in triangles)
            edges=[B[x][y] for y,P in enumerate(hs) for x in P]
            assert len(edges)==len(set(edges)) and sum(edges)==(BL&A)
            assert all(not((F^BL)&B[y][z]) or F&B[x][z] or F&B[q][y]
                for y,z in combinations(range(n),2) for x in hs[y] for q in hs[z])
            yield BL,hs,wk

expected={113631:105,113663:420,262143:35,375791:210,376319:840,376830:105,393151:420,458751:420,1015807:105}
prev=[(0,1)]
for n in range(1,8):
    E,B,cli,_=geom(n)
    reps=grow_representatives(prev,n) if n>1 else prev
    prev=reps;assert len(reps)==[0,1,2,4,11,34,156,1044][n]
    fail={};passed=skipped=0
    cl6=[cli(S) for S in combinations(range(n),6)]
    for F,size in reps:
        if any(F&t==t for t in cl6):skipped+=size;continue
        P=next(palette(F,n),None)
        if P is None:
            fail[F]=size
            assert any(F&cli(S)==cli(S) for S in combinations(range(n),5))
        else:passed+=size
    assert passed+skipped+sum(fail.values())==1<<len(E)
    assert fail==(expected if n==7 else {})
    print('independent all-permutation vertex-extension census',n,len(reps),passed,skipped,fail,flush=True)
# Instead of author wedge DFS, enumerate independent NAE colorings
# and every oriented eligible edge bitset. Gather complete witness wedge set.
E,B,cli,_=geom(7)
for F,k in [(262143,30),(458751,50),(1015807,30)]:
    got={w for _,_,w in palette(F,7,rep=True)}
    assert len(got)==k
    universal=[y for y in range(7) if all(y==z or F&B[y][z] for z in range(7))]
    non=set(range(7))-set(universal)
    required={(y,x,z) for y in universal for x,z in combinations(sorted(non),2)}
    assert required<=got
    if F==458751:
        A=F&~inactive_universal_pairs(F,7,B)
        assert all((y,x,z) in got for y in range(7) for x,z in combinations([i for i in range(7) if A&B[y][i]],2))
    print('independent all wedge bitsets',F,len(got),'required',len(required),flush=True)
# Six K6-e plus extra: independently build and verify actual
# required repeated pairs by blue quotient cycle and explicit
# orientation towards the repeated head via bitsets, check exact F.
six=[113631,113663,375791,376319,376830,393151];allw=0
for F in six:
    J=set(range(6));tw=[(u,v) for u,v in combinations(J,2) if not(F&B[u][v])]
    assert len(tw)==1
    a,b=tw[0];Y=sorted(J-{a,b});cls={a:0,b:0,**{v:i+1 for i,v in enumerate(Y)}};Ne=[x for x in J if F&B[x][6]]
    cycles=[(0,)+tail for tail in permutations(range(1,5)) if tail[0]<tail[-1]]
    got=set()
    for cyc in cycles:
        near={frozenset((cyc[j],cyc[(j+1)%5])) for j in range(5)}
        Jblue=sum(B[u][v] for u,v in combinations(J,2) if F&B[u][v] and frozenset((cls[u],cls[v])) in near)
        # Try all red-added or single-blue-added edges to c; do not
        # preassign compatible c orientation or rely on author choice.
        for cx in [None]+Ne:
            BL=Jblue+(0 if cx is None else B[cx][6])
            if any((BL&t)==t or ((F^BL)&t)==t for t in geom(7)[3]):continue
            for hs,w in assignments(F,BL,F,7,E,B,True):
                if w[0]<6 and w[1]<6 and w[2]<6:
                    got.add(w)
    req={(y,x,z) for y in J for x,z in combinations([u for u in sorted(J) if F&B[y][u]],2)}
    assert req<=got;allw+=len(req)
    print('six independent explicit quotient wedge bank',F,len(req),len(got),flush=True)
assert allw==312
# Abstract y-holder lower bound: arbitrary within-group overlaps only
# across twins A,B, all five pair conflicts witnessed by actual
# triangle-free exterior edges. Exhaustive search below union8,
# branches choose a witness for an uncovered group pair.
def contact_possible(sizes):
    s1,s2,s3,a,b,o=sizes
    M=[1]*s1+[2]*s2+[4]*s3+[8]*a+[16]*b+[24]*o
    n=len(M);pairs=list(combinations(range(5),2));edges=[]
    for u,v in combinations(range(n),2):
        if M[u]&M[v]:continue
        cover=sum(1<<i for i,(j,k) in enumerate(pairs) if ((M[u]>>j&1) and (M[v]>>k&1)) or ((M[v]>>j&1) and (M[u]>>k&1)))
        if cover:edges.append((u,v,cover))
    cand=[[x for x in edges if x[2]>>i&1] for i in range(10)]
    N=[0]*n
    def search(remaining):
        if not remaining:return True
        options=[]
        for i in range(10):
            if remaining>>i&1:
                cs=[(u,v,c) for u,v,c in cand[i] if not(N[u]&N[v])]
                if not cs:return False
                options.append(cs)
        for u,v,c in min(options,key=len):
            N[u]|=1<<v;N[v]|=1<<u
            found=search(remaining&~c)
            N[u]^=1<<v;N[v]^=1<<u
            if found:return True
        return False
    return search((1<<10)-1)
profiles=[]
for sizes in product(range(1,4),range(1,4),range(1,4),range(1,4),range(1,4),range(3)):
    if sum(sizes)<=7:profiles.append(sizes);assert not contact_possible(sizes),sizes
assert contact_possible((1,1,2,2,2,0))
print('independent union8 contact bound: impossible sizes',len(profiles),'attained at8 with disjoint sizes1,1,2,2,2',flush=True)
# New actual literal owner checks, arbitrary clique ranks; independent
# maximal cliques via Bron-Kerbosch, actual exact active core edges.
def actual_owners(N):
    out=[]
    def visit(R,P,X):
        if not P and not X:
            if len(R)>=2:out.append(frozenset(R))
            return
        pivot=max(P|X,key=lambda u:len(P&N[u]),default=None)
        for v in list(P-(N[pivot] if pivot is not None else set())):
            visit(R|{v},P&N[v],X&N[v]);P.remove(v);X.add(v)
    visit(set(),set(range(len(N))),set())
    return out
def make(n,edges):
    N=[set() for _ in range(n)]
    for u,v in edges:N[u].add(v);N[v].add(u)
    return N
def tri_free(edges,n):
    return not any((a,b) in edges and (a,c) in edges and (b,c) in edges for a,b,c in combinations(range(n),3))
def literal_payer(N,k,BL,hs,owners):
    E,B,_,_=geom(k);red={(u,v) for u in range(len(N)) for v in N[u] if u<v and (u>=k or (v<k and not BL&B[u][v]))}
    for K in owners:
        if len(K)==2:red.add(tuple(sorted(K)));continue
        C=sorted(u for u in K if u<k);D=sorted(u for u in K if u>=k)
        if len(C)==2 and len(D)==1 and BL&B[C[0]][C[1]]:
            a,b=C
            if a in hs[b]:red.add((b,D[0]))
            else:assert b in hs[a];red.add((a,D[0]))
    assert tri_free(red,len(N))
    assert all(any(e in red for e in combinations(sorted(K),2)) for K in owners)
    return red
rng=random.Random(434699);tests=good=nonbip=activeUniversal=0
for k in range(2,7):
    for i in range(90):
        d=7;n=k+d;E,B,cli,_=geom(k);F=sum(1<<j for j in range(len(E)) if rng.random()<.54)
        E0=[e for j,e in enumerate(E) if F>>j&1];D=[(k+j,k+(j+1)%d) for j in range(d)];D=[tuple(sorted(e)) for e in D]
        # Fixed C7 subset, plus random chord only when preserving TF.
        D=set(D) if i%2 else set(e for e in D if rng.random()<.82)
        cand=list(combinations(range(k,n),2));rng.shuffle(cand)
        for e in cand:
            if rng.random()<.2 and tri_free(D|{e},n):D.add(e)
        if i%2:nonbip+=1
        cross=[(u,v) for u in range(k) for v in range(k,n) if rng.random()<.52]
        N=make(n,E0+list(D)+cross);O=actual_owners(N)
        Abits={B[a][b] for K in O if len(K)==3 for C in [sorted(u for u in K if u<k)] if len(C)==2 for a,b in [C]}
        A=sum(Abits);activeUniversal+=bool(A&inactive_universal_pairs(F,k,B))
        P=next(palette(F,k,A),None);tests+=1
        if P is None:continue
        BL,hs,_=P;literal_payer(N,k,BL,hs,O);good+=1
print('independent full actual hosts',tests,'certified',good,'fixed odd C7 exteriors',nonbip,'actual active universal pair hosts',activeUniversal,flush=True)
# K2,2,1,1,1 residual: exhaustive abstraction of required
# physically exclusive nonholder contacts and cross-group edge constraints.
# Exactly one chosen witness/holder is enough for necessity, and dropping
# unused edges preserves triangle-free. This does not enumerate original hosts.
k2count=0
for L in (4,5):
    group_sizes=[(1,1,1,1)] if L==4 else [tuple(2 if i==j else 1 for i in range(4)) for j in range(4)]
    for sizes in group_sizes:
        groups=[i for i,k in enumerate(sizes) for _ in range(k)]
        for M in range(2,8-L):
            # For each nonholder, single exclusive label it can witness
            # in A and in B (or no compatible exclusive label).
            patterns=list(product((-1,0,1),(-1,2,3)))
            for ww in product(patterns,repeat=M):
                choices=[[j for j,t in enumerate(ww) if g in t] for g in groups]
                if not all(choices):continue
                for attach in product(*choices):
                    k2count+=1
                    # A required cross group pair must have a witness
                    # edge between holders with different chosen nonholder.
                    # If same nonholder, that edge creates a triangle.
                    goodcross=all(any(attach[u]!=attach[v] for u,g in enumerate(groups) for v,h in enumerate(groups) if g==a and h==b) for a in (0,1) for b in (2,3))
                    assert not goodcross,(sizes,ww,attach)
assert k2count
print('independent K2 residual all compatible exclusive witness allocations',k2count,'all fail cross conflict',flush=True)
print('ALL INDEPENDENT CHECKS PASS',flush=True)
