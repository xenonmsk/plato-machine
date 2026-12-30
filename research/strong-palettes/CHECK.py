import itertools as I,random,math
from collections import defaultdict
R=random.Random(3030)
def E(x,y):return tuple(sorted((x,y)))
def tri(V,F):return [set(t) for t in I.combinations(sorted(V),3) if all(E(*e) in F for e in I.combinations(t,2))]
def neigh(v,V,F):return {w for w in V if w!=v and E(v,w) in F}
def strong(V,F,B,P):
 assert all(E(x,y) in B for y,x in P.items()) and len(P)==len(B)
 assert {E(x,y) for y,x in P.items()}==B
 assert not tri(V,B) and not tri(V,F-B)
 assert all(y not in P or z not in P or E(P[y],z) in F or E(P[z],y) in F for y,z in F-B)
def owners(V,F):
 adj={v:neigh(v,V,F) for v in V};ans=[]
 def bk(R,P,X):
  if not P and not X:
   if len(R)>=2:ans.append(frozenset(R))
   return
  u=max(P|X,key=lambda z:len(P&adj[z]),default=None)
  for v in list(P-(adj[u] if u is not None else set())):
   bk(R|{v},P&adj[v],X&adj[v]);P.remove(v);X.add(v)
 bk(set(),set(V),set());return ans
def gluing(C,D,F,G,B,P,verify=True):
 os=owners(C|D,G);red=(F-B)|{e for e in G if set(e)<=D}
 for W in os:
  if len(W)==2:red.add(tuple(sorted(W)))
  if len(W)==3 and len(W&C)==2:
   e=tuple(sorted(W&C))
   if e in B:
    h=next(y for y,x in P.items() if E(x,y)==e)
    red.add(E(h,next(iter(W&D))))
 paid=all(any(E(*e) in red for e in I.combinations(W,2)) for W in os)
 assert paid
 clean=not tri(C|D,red)
 if verify: assert clean
 return clean
def exterior(C,F,d=5):
 D=set(range(max(C,default=-1)+1,max(C,default=-1)+1+d));DD=sorted(D);G=set(F)
 G|={E(x,y) for x in DD[:d//2] for y in DD[d//2:] if R.random()<0.45}
 G|={E(x,y) for x in C for y in D if R.random()<0.42}
 return D,G
def extend(V,F,B,P,v,N):
 J={e for e in F if set(e)<=N};JR=J-B
 if JR:
  candidates=[p for p in N if all(p in e for e in JR) and all(E(p,y) in F for y in N-{p})]
  assert candidates; p=R.choice(candidates);B.add(E(p,v));P[v]=p
 F|={E(v,y) for y in N};V.add(v);strong(V,F,B,P)
def seed6():
 for n in range(1,7):
  V=set(range(n));edges=list(I.combinations(range(n),2));ind={e:k for k,e in enumerate(edges)}
  Ts=[sum(1<<ind[e] for e in I.combinations(t,2)) for t in I.combinations(range(n),3)];bad=[]
  for F in range(1<<len(edges)):
   B=F;ok=False
   while True:
    red=F^B
    if B.bit_count()<=n and all(T&red!=T and T&B!=T for T in Ts):
     BE=[e for k,e in enumerate(edges) if B>>k&1];RE=[e for k,e in enumerate(edges) if red>>k&1]
     for bits in I.product((0,1),repeat=len(BE)):
      p={};valid=True
      for (x,y),b in zip(BE,bits):
       if b:x,y=y,x
       if y in p:valid=False;break
       p[y]=x
      if not valid:continue
      if all(y not in p or z not in p or (F>>ind[E(p[y],z)]&1) or (F>>ind[E(p[z],y)]&1) for y,z in RE):ok=True;break
    if ok or B==0:break
    B=(B-1)&F
   if not ok:bad.append(F)
  assert len(bad)==(16 if n==6 else 0)
  assert n!=6 or all(x.bit_count()>=14 for x in bad)
  print('STRONG_SEED',n,1<<len(edges),len(bad))
def select(HV,HE):
 deg={v:neigh(v,HV,HE) for v in HV};K=[v for v in HV if len(deg[v])==3]
 for c in I.product(*[sorted(deg[v]) for v in K]):
  if len(set(c))!=len(c):continue
  p=dict(zip(K,c))
  if any(p.get(w)==v for v,w in p.items()):continue
  return p
def line_palette(HV,HE,out):
 Es=sorted(HE);C=set(range(len(Es)));F={E(i,j) for i,j in I.combinations(C,2) if set(Es[i])&set(Es[j])}
 B=set();P={}
 for v,w in out.items():
  ids=[i for i,e in enumerate(Es) if v in e];assert len(ids)==3
  h=Es.index(E(v,w));p=next(i for i in ids if i!=h);B.add(E(p,h));assert h not in P;P[h]=p
 strong(C,F,B,P);return C,F,B,P
def matching_source_tests():
 count=success=fail=0
 for _ in range(320):
  HV=set(range(R.randrange(4,10)));HE=set()
  for e in R.sample(list(I.combinations(HV,2)),math.comb(len(HV),2)):
   if R.random()<0.45 and all(len(neigh(v,HV,HE))<3 for v in e) and not tri(HV,HE|{e}):HE.add(e)
  out=select(HV,HE);count+=1
  if out is None:fail+=1;continue
  success+=1;C,F,B,P=line_palette(HV,HE,out);D,G=exterior(C,F);gluing(C,D,F,G,B,P)
 for n in [4,5,6,9,15,32]:
  HV=set(range(2*n));HE={E(i,(i+1)%n) for i in range(n)}|{E(i+n,(i+1)%n+n) for i in range(n)}|{E(i,i+n) for i in range(n)}
  assert not tri(HV,HE)
  out={i:(i+1)%n for i in range(n)}|{i+n:(i+1)%n+n for i in range(n)}
  C,F,B,P=line_palette(HV,HE,out)
  assert all(len(neigh(v,C,F))==4 for v in C)
  if n<=9:
   D,G=exterior(C,F);gluing(C,D,F,G,B,P)
 # explicit bridged cubic triangle-free source with no perfect matching:
 # central vertex connects to 3 odd sides, each subdivided K3,3
 HV={0};HE=set()
 for j in range(3):
  b=1+7*j;HV|=set(range(b,b+7));HE|={E(b+i,b+k) for i in range(3) for k in range(3,6) if (i,k)!=(0,3)}|{E(b,b+6),E(b+3,b+6),E(0,b+6)}
 assert len(HV)==22 and len(HE)==33 and all(len(neigh(v,HV,HE))==3 for v in HV) and not tri(HV,HE)
 def perfect(S):
  if not S:return True
  v=min(S);return any(perfect(S-{v,w}) for w in neigh(v,S,HE))
 assert not perfect(HV)
 print('SOURCE',count,success,fail,'PRISMS',6,'BRIDGE_ADVERSE',22,33)
def peel_tests():
 total=0;types=[0,0,0]
 for _ in range(180):
  C=set(range(5));F={E(i,j) for i,j in I.combinations(C,2)};B={E(i,(i+1)%5) for i in C};P={(i+1)%5:i for i in C}
  strong(C,F,B,P)
  for v in range(5,15):
   cs=[[],[],[]]
   for n in range(1,min(4,len(C))+1):
    for N0 in I.combinations(C,n):
     N=set(N0);J={e for e in F if set(e)<=N}
     if not J:cs[0].append(N)
     elif any(all(k in e for e in J) and len(J)==len(N)-1 for k in N):cs[1].append(N)
     elif len(N)==3 and len(J)==3:cs[2].append(N)
   t=R.choice([i for i,x in enumerate(cs) if x]);N=R.choice(cs[t]);types[t]+=1
   extend(C,F,B,P,v,N)
  D,G=exterior(C,F);gluing(C,D,F,G,B,P);total+=1
 print('PEEL',total,types)
def palette_conflict_trials():
 settings=combos=exactbad=0
 for _ in range(60):
  k=3;C=set(range(3*k));Ts=[set(range(3*i,3*i+3)) for i in range(k)]
  F=set().union(*[{E(*e) for e in I.combinations(T,2)} for T in Ts])
  for x,y in R.sample(list(I.combinations(C,2)),math.comb(len(C),2)):
   if x//3!=y//3 and R.random()<.30 and not any(E(x,z) in F and E(y,z) in F for z in C-{x,y}):F.add(E(x,y))
  D,G=exterior(C,F,5);os=owners(C|D,G);opts=[list(I.permutations(sorted(T),2)) for T in Ts]
  W={E(x,y):{next(iter(U&D)) for U in os if len(U)==3 and U&C=={x,y}} for T in Ts for x,y in I.combinations(T,2)}
  for cs in I.product(*opts):
   B={E(x,y) for x,y in cs};P={y:x for x,y in cs}
   conflict=any(E(y,z) in F and W[E(x,y)]&W[E(q,z)] for (x,y),(q,z) in I.combinations(cs,2))
   clean=gluing(C,D,F,G,B,P,False);assert clean!=conflict
   combos+=1;exactbad+=conflict
  settings+=1
 # forced 4-conflict physical option
 C=set(range(9));Ts=[set(range(3*i,3*i+3)) for i in range(3)]
 F=set().union(*[{E(*e) for e in I.combinations(T,2)} for T in Ts])|{(0,3),(0,6)}
 D={9,10};G=F|{E(v,x) for v,N in [(9,[0,1,3,4,6,7]),(10,[0,1,3,5,6,8])] for x in N}
 os=owners(C|D,G)
 assert all(frozenset(x) in os for x in [(9,0,1),(10,0,1),(9,3,4),(10,3,5),(9,6,7),(10,6,8)])
 for pred,h,v in [(4,3,9),(5,3,10),(7,6,9),(8,6,10)]:
  assert frozenset((v,1,0)) in os and frozenset((v,pred,h)) in os
 print('COHOLDER',settings,combos,exactbad,'FOUR_SATURATION',4,2)
def subcubic_tests():
 for _ in range(80):
  C=set(range(18));F=set();B=set();P={}
  Ts=[set(range(i,i+3)) for i in [0,3,6]]
  for T in Ts:F|={E(*e) for e in I.combinations(T,2)}
  dia={9,10,11,12};F|={E(*e) for e in I.combinations(dia,2) if E(*e)!=(11,12)};B.add((9,10));P[10]=9
  K4={13,14,15,16};F|={E(*e) for e in I.combinations(K4,2)};B|={(13,14),(15,16)};P[14]=13;P[16]=15
  free=list(range(9))+[11,12,17];R.shuffle(free)
  for a,b in zip(free[::2],free[1::2]):
   if a//3==b//3 and a<9 and b<9:continue
   if set([a,b])=={11,12}:continue
   F.add(E(a,b))
  a=next(c for c in I.product(*[sorted(T) for T in Ts]) if all(E(*e) not in F for e in I.combinations(c,2)))
  for T,h in zip(Ts,a):
   p=next(x for x in T if x!=h);B.add(E(h,p));P[h]=p
  assert max(len(neigh(v,C,F)) for v in C)<=3
  strong(C,F,B,P);D,G=exterior(C,F);gluing(C,D,F,G,B,P)
 print('SUBCUBIC_SEEDS',80)
seed6();matching_source_tests();peel_tests();palette_conflict_trials();subcubic_tests()
