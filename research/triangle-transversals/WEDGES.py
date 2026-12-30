from itertools import combinations
n=7
E=list(combinations(range(n),2));bits=[[0]*n for _ in range(n)]
for i,(a,b) in enumerate(E):bits[a][b]=bits[b][a]=1<<i
tris=[bits[a][b]|bits[a][c]|bits[b][c] for a,b,c in combinations(range(n),3)]
for F in [262143,458751,1015807]:
 T=[t for t in tris if t&F==t];U=[v for v in range(n) if all(v==w or F&bits[v][w] for w in range(n))]
 I=sum(bits[v][w] for v,w in combinations(U,2));A=F&~I;out={}
 B=F
 while True:
  if all(t&B!=t and t&(F^B)!=t for t in T):
   D=B&A;R=F^B
   if D.bit_count()<=n+1:
    ids=[i for i in range(len(E)) if D>>i&1];p=[[] for _ in range(n)]
    def dfs(j,dup=None):
     if j==len(ids):
      if dup is None:return
      v=dup;x,z=sorted(p[v]);out.setdefault((v,x,z),(B,tuple(tuple(a) for a in p)));return
     u,v=E[ids[j]]
     for x,y in [(u,v),(v,u)]:
      if len(p[y])>=2 or (len(p[y])==1 and dup is not None):continue
      if any(R&bits[y][z] and not(F&bits[x][z] or F&bits[q][y]) for z,qs in enumerate(p) for q in qs):continue
      change=dup if not p[y] else y
      p[y].append(x);dfs(j+1,change);p[y].pop()
    dfs(0)
  if B==0:break
  B=(B-1)&F
 print(F,'wedge',len(out),'active',A.bit_count(),flush=True)
 for v in range(7):
  N=[x for x in range(7) if A&bits[v][x]]
  got=[(x,z) for x,z in combinations(N,2) if (v,x,z) in out]
  print(v,'N',N,'got',got,'missing',[(x,z) for x,z in combinations(N,2) if (v,x,z) not in out],flush=True)
 # independently verify exact witnesses
 for (v,x,z),(B,P) in out.items():
  R=F^B;D=B&A
  assert len(P[v])==2 and P[v]==tuple(P[v]) and set(P[v])=={x,z}
  assert all(len(P[y])<=1 for y in range(n) if y!=v)
  assert sum(bits[q][y] for y,Q in enumerate(P) for q in Q)==D
  assert all(t&B!=t and t&R!=t for t in T)
  assert all(not(R&bits[y][z0]) or F&bits[x0][z0] or F&bits[q][y] for y,Q in enumerate(P) for x0 in Q for z0,S in enumerate(P) for q in S)
