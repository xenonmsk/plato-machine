import itertools as it, random, json, math
from collections import defaultdict,Counter
from functools import lru_cache
R=random.Random(723);C=Counter()
def E(a,b):return tuple(sorted((a,b)))
def edges(S):return set(it.combinations(sorted(S),2))
def subs(S):
 S=list(S)
 for m in range(1<<len(S)):
  yield frozenset(S[i] for i in range(len(S)) if (m>>i)&1)
def setup(n,es):
 V=frozenset(range(n));es=set(es)
 N={v:frozenset(w for w in V if E(v,w) in es) for v in V}
 tris=tuple(frozenset(t) for t in it.combinations(V,3) if edges(t)<=es)
 # Bron-Kerbosch maximal clique enumeration, independently of author exhaustive subset tests.
 own=[]
 def bk(Q,P,X):
  if not P and not X:
   if len(Q)>=2:own.append(frozenset(Q))
   return
  u=max(P|X,key=lambda z:len(P&N[z]))
  for v in list(P-N[u]):
   bk(Q|{v},P&N[v],X&N[v]);P=P-{v};X=X|{v}
 bk(frozenset(),V,frozenset())
 assert all(edges(q)<=es and not any(q<=N[v] for v in V-q) for q in own)
 bare={next(iter(edges(q))) for q in own if len(q)==2}
 return V,es,N,tris,tuple(own),bare
def bank(S,O):return all(not q<=S for q in O)
def ind(S,es):return not(edges(S)&es)
def mxbank(S,O):return max(map(len,(x for x in subs(S) if bank(x,O))))
def alpha(S,es):return max(map(len,(x for x in subs(S) if ind(x,es))))
def covers(V,es,tris):
 # Choose largest triangle-free induced exterior, then min core edges.
 best=None;res=[]
 for D in subs(V):
  if any(t<=D for t in tris):continue
  C=V-D;s=(-len(D),len(edges(C)&es))
  if best is None or s<best:best=s;res=[C]
  elif s==best:res.append(C)
 return res
def palette(S,es,tris):
 ed=sorted(edges(S)&es);ts=[edges(t) for t in tris if t<=S]
 for _ in range(60):
  B={e for e in ed if R.randrange(2)}
  if all(0<len(t&B)<3 for t in ts):return B
 return None
def test_palette(V,es,N,ts,own,bare,L,H,D,BL,BH,heads):
 var=sorted(e for e in es if len(set(e)&L)==1 and len(set(e)&H)==1)
 if len(var)>11:return
 idx={e:i for i,e in enumerate(var)}
 CL=edges(L)&es;CH=edges(H)&es;ED=edges(D)&es
 Hsp=set();trig=defaultdict(list)
 for q in own:
  if len(q)!=3 or len(q&D)!=1:continue
  x=next(iter(q&D));f=next(iter(edges(q-D)))
  if f in BH:Hsp.add(E(x,heads[f]))
  elif f in idx:
   c=next(v for v in f if v in L);trig[E(c,x)].append(idx[f])
 P0=ED|(CH-BH)|Hsp
 if any(edges(t)<=P0 for t in ts):C['rejected_high_base']+=1;return
 # Red edge is OR of minimal conjunctions of variable literals.
 # Generate forbidden clauses by distributing over physical triangles;
 # add blue-core triangles separately. No pre-enumerated four clause types.
 def red_support(e):
  if e in (P0 | (CL-BL) |bare):return [()]
  if e in idx:return [((idx[e],0),)]
  if e in trig:return [((i,1),) for i in trig[e]]
  return []
 def blue_support(e):
  if e in BL|BH:return [()]
  if e in idx:return [((idx[e],1),)]
  return []
 forb=set()
 for t in ts:
  for support in [red_support]+([blue_support] if t<=L|H else []):
   for parts in it.product(*(support(e) for e in edges(t))):
    assigned=frozenset(l for P in parts for l in P)
    if any((i,1-v) in assigned for i,v in assigned):continue
    assert 0<len(assigned)<=2
    forb.add(assigned)
 # Independent four clauses as a set, compare exact physical support derivation:
 cp=set()
 for t in ts:
  if t<=L|H and t&L and t&H:
   f=next(e for e in edges(t) if e in CL|CH)
   Z=edges(t)-{f};c=1 if f in BL|BH else 0
   cp.add(frozenset((idx[e],c) for e in Z))
 for c in L:
  x,y=sorted(N[c]&D)
  for i,j in it.product(trig[E(c,x)],trig[E(c,y)]):cp.add(frozenset(((i,1),(j,1))))
 for c,d in CL-BL:
  for x in D:
   for i,j in it.product(trig[E(c,x)],trig[E(d,x)]):cp.add(frozenset(((i,1),(j,1))))
 for x,a in [(next(v for v in e if v in D),next(v for v in e if v in H)) for e in Hsp]:
  for c in L:
   if E(c,a) in idx:
    for i in trig[E(c,x)]:
     j=idx[E(c,a)]
     if i!=j:cp.add(frozenset(((i,1),(j,0))))
 assert cp==forb
 C['independent_exact_formulas']+=1
 if not CH:
  pairs={}
  for cl in forb:
   assert len(cl)==2
   assert len({v for i,v in cl})==1
   pair=tuple(sorted(i for i,v in cl));sign=next(iter(cl))[1]
   if pair in pairs:assert pairs[pair]==sign
   pairs[pair]=sign
  C['monotone_unique_pairs']+=1
 sat=0
 for bits in it.product((0,1),repeat=len(var)):
  allowed=not any(all(bits[i]==v for i,v in cl) for cl in forb)
  red={e for e in es if any(all(bits[i]==v for i,v in term) for term in red_support(e))}
  blue=BL|BH|{e for e in var if bits[idx[e]]}
  good=not any(edges(t)<=red or (t<=L|H and edges(t)<=blue) for t in ts)
  assert allowed==good
  if good:
   assert all(edges(q)&red for q in own)
   sat+=1
  C['assignment_checks']+=1
 C['sat_word']+=sat
 return sat,forb
def assess(n,es):
 V,es,N,ts,own,bare=setup(n,es)
 C['host']+=1
 for cover in covers(V,es,ts):
  D=V-cover;L=frozenset(c for c in cover if len(N[c]&D)==2);H=cover-L
  assert all((edges(N[c]&D)&es) for c in cover)
  fib=defaultdict(set)
  for c in L:fib[N[c]&D].add(c)
  for X,Y in it.combinations(fib,2):assert not X&Y
  for X,Ls in fib.items():
   assert edges(Ls)<=es and all(N[x]&L==Ls for x in X)
  C['covers']+=1
  C['multi_fibre']+=any(len(Ls)>1 for Ls in fib.values())
  QB={frozenset(X|Ls):frozenset(Ls) for X,Ls in fib.items() if frozenset(X|Ls) in own}
  mixing={q for q in own if q<=D|L and q&D and q&L}
  assert mixing==set(QB)
  LD=[q for q in own if q<=L]
  BD=bare&edges(D);ED=edges(D)&es
  A=list(q for q in own if len(q&D)==1 and q&cover)
  assert all(q&H for q in A)
  best=mxbank(D|L,own)
  actual=0
  bL=mxbank(L,own)
  for I in subs(D):
   if ind(I,BD):
    ban=tuple(Ls for Q,Ls in QB.items() if Q-L<=I)
    actual=max(actual,len(I)+mxbank(L,tuple(LD)+ban));C['fibre_bank_queries']+=1
  assert actual==best
  assert alpha(D,ED)+bL<=best
  for T in subs(fib):
   bans=tuple(frozenset(fib[X]) for X in T if frozenset(X|fib[X]) in own)
   a=alpha(D,ED-{next(iter(edges(X))) for X in T})
   b=mxbank(L,tuple(LD)+bans)
   assert a+b<=best;C['matching_deletion']+=1
  bG=mxbank(V,own)
  for S in subs(cover):
   if bank(S,own):
    X={next(iter(q&D)) for q in A if (q-D)<=S}
    for I in subs(D):
     if ind(I,ED):
      assert bank(S|I,own)==notbool(I&X)
      C['trace_bank']+=1
  for J in subs(H):
   if ind(J,es):
    Lr=L-frozenset.union(*[N[v]&L for v in J],frozenset())
    Dr=D-{x for x in D if any(E(x,j) in bare for j in J)}
    assert len(J)+mxbank(Lr,own)+alpha(Dr,ED)<=bG
    C['independent_high_bank']+=1
  for _ in range(4):
   BL=palette(L,es,ts);BH=palette(H,es,ts)
   if BL is None or BH is None:continue
   heads={e:R.choice(e) for e in BH}
   test_palette(V,es,N,ts,own,bare,L,H,D,BL,BH,heads)
def notbool(x):return not bool(x)
for n in range(1,6):
 ed=list(it.combinations(range(n),2))
 for m in range(1<<len(ed)):
  assess(n,[e for j,e in enumerate(ed) if m>>j&1])
for i in range(220):
 n=R.randrange(6,10);es=[e for e in it.combinations(range(n),2) if R.random()<R.choice([.2,.35,.5,.75,.9])]
 assess(n,es)
# Primary Bikov min-degree theorem independent bounded neighborhood replay.
# Generate all unlabeled trianglefree graphs through7 by extension and canonical
# permutation inside degree classes, not networkx or an external graph database.
def canonical(n,es):
 es=set(es);groups=defaultdict(list)
 for v in range(n):groups[sum(v in e for e in es)].append(v)
 ordered=[groups[k] for k in sorted(groups)]
 best=None
 for P in it.product(*(it.permutations(g) for g in ordered)):
  seq=tuple(it.chain.from_iterable(P));inv={v:i for i,v in enumerate(seq)}
  code=tuple(sorted(E(inv[a],inv[b]) for a,b in es))
  if best is None or code<best:best=code
 return best
Gs={()}
hist=[]
for n in range(1,8):
 new=set()
 for old in Gs:
  for S in subs(range(n-1)):
   if ind(S,set(old)):
    es=set(old)|{(i,n-1) for i in S}
    new.add(canonical(n,es))
 Gs=new;hist.append(len(Gs))
 # exact all edge colorings and every spoke possible, extension of neighborhood.
 for edges0 in Gs:
  for word in it.product((0,1),repeat=len(edges0)):
   assert any(all(not(s[a]==s[b]==col) for (a,b),col in zip(edges0,word)) for s in it.product((0,1),repeat=n))
   C['bikov_colored_neighborhoods']+=1
assert hist==[1,2,3,7,14,38,107]
print('all unlabeled trianglefree neighborhood counts:',hist)
# Independent contact graph pseudoforest and unique odd cycle block samples;
# explicit constructive alternating assignment then exhaustive check for small.
def connected_components(n,es):
 N=[set() for _ in range(n)]
 for a,b in es:N[a].add(b);N[b].add(a)
 todo=set(range(n));cc=[]
 while todo:
  Q={todo.pop()};stack=list(Q)
  while stack:
   v=stack.pop()
   for u in list(N[v]&todo):todo.remove(u);Q.add(u);stack.append(u)
  cc.append(Q)
 return cc
def sat_clause(n,signed):
 return any(all(not(z[u]==z[v]==bad) for u,v,bad in signed) for z in it.product((0,1),repeat=n))
# all simple unlabelled triangle-free not enough; random pseudoforest incl odd triangle.
for _ in range(1500):
 n=R.randrange(3,10);es={E(i,R.randrange(i)) for i in range(1,n)}
 if R.randrange(2):
  avail=edges(range(n))-es
  if avail:es.add(R.choice(list(avail)))
 signs=[(u,v,R.randrange(2)) for u,v in es]
 assert sat_clause(n,signs);C['pseudoforest_signed']+=1
# One odd cycle block with a bipartite K_{2,t} block sharing ONE articulation,
# optionally further tree attachments; arbitrary signs, actual monotone formula.
for _ in range(300):
 k=R.choice([3,5,7]);t=R.choice([2,3]);n=k+t+1
 es={E(i,(i+1)%k) for i in range(k)}|{E(x,y) for x in (0,k) for y in range(k+1,k+t+1)}
 signs=[(u,v,R.randrange(2)) for u,v in es]
 assert sat_clause(n,signs);C['odd_block_signed']+=1
# Independent checks of actual hand-built controls from immutable author
# control JSON. Use physical graph and own support-derivation, not author clauses.
data=json.loads(__import__('sys').stdin.read())
for z in data:
 name=z['fixture']
 if name in ('twoD','twoL','shield'):
  V,es,N,ts,own,bare=setup(z['n'],set(map(tuple,z['E'])))
  C0=frozenset(z['C']);L=frozenset(z['L']);H=frozenset(z['H']);D=V-C0
  BH={(3,4)} if name=='shield' else set()
  heads={(3,4):3} if BH else {}
  out=test_palette(V,es,N,ts,own,bare,L,H,D,set(),BH,heads)
  assert out is not None
  f=out[1]
  assert any(all(z['bits'][i]==v for i,v in cl) for cl in f)
  C['physical_direct_adverses']+=1
 elif name=='invalid overlapping pairs':
  assert E(0,1) in set(map(tuple,z['E']))
  C['physical_direct_adverses']+=1
 else:
  n=z['n'];es=set(map(tuple,z['edges']));L=frozenset(range(9));H=frozenset([9]);D=frozenset(range(n))-L-H
  V,es,N,ts,own,bare=setup(n,es)
  out=test_palette(V,es,N,ts,own,bare,L,H,D,set(map(tuple,z['bad_BL'])),set(),{})
  assert out[0]==0
  out=test_palette(V,es,N,ts,own,bare,L,H,D,edges(L)&es,set(),{})
  assert out[0]==73
  C['physical_direct_adverses']+=1
print(json.dumps(dict(C),sort_keys=True,indent=2))
