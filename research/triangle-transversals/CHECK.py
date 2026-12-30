from itertools import combinations, permutations
from collections import Counter
import random

def model(n):
 E=list(combinations(range(n),2));bits=[[0]*n for _ in range(n)]
 for i,(a,b) in enumerate(E):bits[a][b]=bits[b][a]=1<<i
 tris=[bits[a][b]|bits[a][c]|bits[b][c] for a,b,c in combinations(range(n),3)]
 maps=[]
 for i in range(n-1):
  p=list(range(n));p[i],p[i+1]=p[i+1],p[i]
  maps.append([bits[p[a]][p[b]] for a,b in E])
 return E,bits,tris,maps

def reps(n):
 E,bits,tris,maps=model(n);seen=bytearray(1<<len(E))
 def perm(x,mp):
  z=0
  while x:
   y=x&-x;z|=mp[y.bit_length()-1];x^=y
  return z
 for x in range(len(seen)):
  if seen[x]:continue
  Q=[x];seen[x]=1
  for y in Q:
   for mp in maps:
    z=perm(y,mp)
    if not seen[z]:seen[z]=1;Q.append(z)
  yield x,len(Q)

def cert(n,F,actual=None):
 E,bits,tris,maps=model(n);T=[t for t in tris if t&F==t]
 U=[v for v in range(n) if all(v==w or F&bits[v][w] for w in range(n))]
 I=sum(bits[v][w] for v,w in combinations(U,2))
 A=F&~I if actual is None else actual
 if not T:return (0,[-1]*n,A)
 Fidx=[i for i in range(len(E)) if A>>i&1]
 Iidx=[i for i in range(len(E)) if (F&~A)>>i&1]
 for k in range(min(n,len(Fidx))+1):
  for ids in combinations(Fidx,k):
   D=sum(1<<i for i in ids)
   if any(t&D==t for t in T):continue
   for sub in range(1<<len(Iidx)):
    B=D|sum(1<<i for j,i in enumerate(Iidx) if sub>>j&1);R=F^B
    if any(t&B==t or t&R==t for t in T):continue
    p=[-1]*n
    def dfs(j):
     if j==len(ids):return list(p)
     u,v=E[ids[j]]
     for x,y in [(u,v),(v,u)]:
      if p[y]!=-1:continue
      if any(q!=-1 and R&bits[y][z] and not(F&bits[x][z] or F&bits[q][y]) for z,q in enumerate(p)):continue
      p[y]=x;r=dfs(j+1)
      if r is not None:return r
      p[y]=-1
    z=dfs(0)
    if z is not None:
     # DIRECT separate verification of all returned palette conditions
     assert B&~F==0 and all(t&B!=t and t&R!=t for t in T)
     actual_edges=[bits[q][y] for y,q in enumerate(z) if q>=0]
     assert len(actual_edges)==len(set(actual_edges)) and sum(actual_edges)==B&A
     assert all(not(R&bits[y][z0]) or F&bits[x][z0] or F&bits[q][y] for y,x in enumerate(z) if x>=0 for z0,q in enumerate(z) if q>=0)
     return B,z,A
 return None

BAD=[113631,113663,262143,375791,376319,376830,393151,458751,1015807]
expected=[105,420,35,210,840,105,420,420,105]
for n in range(1,8):
 E,bits,tris,_=model(n);cl6=[sum(bits[a][b] for a,b in combinations(S,2)) for S in combinations(range(n),6)]
 total=skipped=0;bad=[];hist=Counter();rnum=0
 for F,orb in reps(n):
  total+=orb;rnum+=1
  if any(k&F==k for k in cl6):skipped+=orb;continue
  C=cert(n,F)
  if C is None:
   bad.append((F,orb))
   assert any(sum(bits[a][b] for a,b in combinations(S,2))&F==sum(bits[a][b] for a,b in combinations(S,2)) for S in combinations(range(n),5))
  else:hist[C[0].bit_count()]+=orb
 assert total==(1<<(n*(n-1)//2))
 assert bad==(list(zip(BAD,expected)) if n==7 else [])
 print("CORE CENSUS",n,rnum,total,skipped,dict(sorted(hist.items())),bad,flush=True)

# Verify six exact 7-core types and every wedge chart; no exterior enumeration
SIX=[113631,113663,375791,376319,376830,393151]
E,bits,tris,_=model(7)
wcount=0
for F in SIX:
 J=set(range(6));tw=[(a,b) for a,b in combinations(J,2) if not(F&bits[a][b])]
 assert len(tw)==1
 a,b=tw[0];Y=sorted(J-{a,b});cls={a:0,b:0,**{v:i+1 for i,v in enumerate(Y)}};Ne=[x for x in J if F&bits[x][6]]
 assert (len(Ne)<=1 or set(Ne)<={a,b} or len(set(Ne)&set(Y))==1 and set(Ne)-set(Y)<={a,b})
 for y in J:
  adj=[x for x in J if F&bits[x][y]]
  for x,z in combinations(adj,2):
   got=False
   for tail in permutations(range(1,5)):
    cyc=(0,)+tail;linked={tuple(sorted((cyc[j],cyc[(j+1)%5]))) for j in range(5)}
    JB=[(u,v) for u,v in combinations(J,2) if F&bits[u][v] and tuple(sorted((cls[u],cls[v]))) in linked]
    if tuple(sorted((x,y))) not in JB or tuple(sorted((z,y))) not in JB:continue
    JBmask=sum(bits[u][v] for u,v in JB);JR=(F&sum(bits[u][v] for u,v in combinations(J,2)))^JBmask
    # literal orientation of theta with selected two heads at y (all others indegree one)
    for assignment in range(1<<len(JB)):
     P=[[] for _ in range(7)]
     for i,(u,v) in enumerate(JB):
      if assignment>>i&1:P[u].append(v)
      else:P[v].append(u)
     if sorted(P[y])!=[x,z] or any(len(P[j])!=1 for j in J-{y}):continue
     # extend c edges: all red if old neighbors no red edge; else one suitable blue
     red_edges=[(u,v) for u,v in combinations(Ne,2) if JR&bits[u][v]]
     if red_edges:
      cand=[q for q in Ne if all(q in e for e in red_edges) and all(t==q or F&bits[q][t] for t in Ne)]
      if not cand:continue
      q=cand[0];P[6]=[q];B=JBmask|bits[q][6]
     else:B=JBmask
     R=F^B
     if any(t&B==t or t&R==t for t in tris):continue
     if any(R&bits[u][v] and not(F&bits[p][v] or F&bits[q][u]) for u in range(7) for v in range(u+1,7) for p in P[u] for q in P[v]):continue
     assert sum(bits[p][u] for u in range(7) for p in P[u])==B
     got=True;break
    if got:break
   assert got,(F,x,y,z)
   wcount+=1
 print("SIX actual core shape and wedges",F,"twins",tw,"cN",Ne,flush=True)
print("isolated repeated-pair exact charts",wcount)
for q in range(5):assert 2*(8)+q+2*(8-q)>=28
print("joint contact bound all q 0..4")
# exact physical controls
def mk(n,edges):
 N=[set() for _ in range(n)]
 for a,b in edges:N[a].add(b);N[b].add(a)
 return N
def owners(N):
 n=len(N);out=[]
 for k in range(2,n+1):
  for s in combinations(range(n),k):
   S=set(s)
   if all(v in N[u] for u,v in combinations(s,2)) and not any(S<=N[v] for v in set(range(n))-S):out.append(S)
 return out
def edges(N):return {(a,b) for a in range(len(N)) for b in N[a] if a<b}
def trianglefree(red,n):return all(not {(a,b),(a,c),(b,c)}<=red for a,b,c in combinations(range(n),3))
def pay(N,k,B,p,own):
 E,bits,*_=model(k);rr={e for e in edges(N) if e[0]>=k or e[1]<k and not B&bits[e[0]][e[1]]}
 for K in own:
  if len(K)==2:rr.add(tuple(sorted(K)))
  if len(K)!=3:continue
  C=sorted(v for v in K if v<k);D=sorted(v for v in K if v>=k)
  if len(C)==2 and len(D)==1 and B&bits[C[0]][C[1]]:
   h=C[0] if p[C[0]]==C[1] else C[1]
   assert p[h]==(C[0] if h==C[1] else C[1])
   rr.add((h,D[0]))
 return rr
# P4 cone: incompatible red core heads create real triangle, each selected source owner genuine
N=mk(5,[(0,1),(1,2),(2,3)]+[(4,i) for i in range(4)]);O=owners(N)
assert {0,1,4} in O and {2,3,4} in O
rr=pay(N,4,model(4)[1][0][1]|model(4)[1][2][3],[-1,0,3,-1],O)
assert not trianglefree(rr,5)
# duplicate head physical adverse C path and adjacent exterior private holders
N=mk(5,[(0,1),(1,2),(3,4),(3,0),(3,1),(4,1),(4,2)]);O=owners(N)
assert {0,1,3} in O and {1,2,4} in O
assert { (3,4),(1,3),(1,4)}<=edges(N)
# universal pair not automatically inactive absent minimality: K6 minus edge plus literal owner
N=mk(7,[e for e in combinations(range(6),2) if e!=(4,5)]+[(0,6),(1,6)])
assert {0,1,6} in owners(N) and N[6]=={0,1}
# five physical groups attain union8, all mutual group edges, exterior TF, exact true triangles
J=[e for e in combinations(range(6),2) if e!=(4,5)]
groups=[[6],[7],[8,9],[10,11],[12,13]];N=mk(14,J+[(0,v) for G in groups for v in G]+[(x,v) for x,G in zip(range(1,6),groups) for v in G]+[(6,7)]+[(6,G[0]) for G in groups[2:]]+[(7,G[1]) for G in groups[2:]]+[(groups[i][0],groups[j][1]) for i,j in combinations(range(2,5),2)])
O=owners(N)
assert all({0,x,v} in O for x,G in zip(range(1,6),groups) for v in G)
assert all(any(v in N[u] for u in A for v in B) for A,B in combinations(groups,2))
assert trianglefree({e for e in edges(N) if e[0]>=6},14)
print("four literal owner/triangle adverse and positive controls")
# independently generated literal random hosts, actual triangle-free exterior, actual A (not presumed empty)
rng=random.Random(2992);npass=0;ncheck=0
for k in range(2,6):
 for t in range(120):
  m=k+5;E,bits,*_=model(k);F=0
  for i,e in enumerate(E):
   if rng.random()<.57:F|=1<<i
  raw=[e for i,e in enumerate(E) if F>>i&1]
  raw += [(k+j,k+(j+1)%5) for j in range(5) if rng.random()<.8]
  raw += [(u,v) for u in range(k) for v in range(k,m) if rng.random()<.55]
  N=mk(m,raw);O=owners(N);A=0
  for K in O:
   C=sorted(v for v in K if v<k)
   if len(K)==3 and len(C)==2:A|=bits[C[0]][C[1]]
  P=cert(k,F,A);ncheck+=1
  if not P:continue
  B,p,_=P;red=pay(N,k,B,p,O)
  assert trianglefree(red,m)
  assert all(any(e[0] in K and e[1] in K for e in red) for K in O)
  npass+=1
print("literal random graph tests",ncheck,"certified payer",npass,flush=True)
print("ALL EXACT CONTROLS PASS",flush=True)
