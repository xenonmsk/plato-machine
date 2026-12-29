#!/usr/bin/env python3
"""Independent: exhaustive small connected-component edge shapes (<=5 residual edges).
No search of original order or host examples. Exact residual cover and triangle counts.
"""
from itertools import combinations,permutations,product
from collections import defaultdict,Counter
from math import comb
def connected(n,E):
 adj=[set() for _ in range(n)]
 for i,j in E:adj[i].add(j);adj[j].add(i)
 S={0};todo=[0]
 while todo:
  for j in adj[todo.pop()]:
   if j not in S:S.add(j);todo.append(j)
 return len(S)==n
def canonical(n,E):
 deg=[0]*n
 for i,j in E:deg[i]+=1;deg[j]+=1
 groups=defaultdict(list)
 for i,d in enumerate(deg):groups[d].append(i)
 G=[groups[d] for d in sorted(groups)]
 ans=None
 for ps in product(*(permutations(g) for g in G)):
  mapping={v:i for i,v in enumerate(sum((tuple(g) for g in ps),()))}
  key=tuple(sorted(tuple(sorted((mapping[i],mapping[j]))) for i,j in E))
  if ans is None or key<ans:ans=key
 return ans
def cover(n,E):
 return min(len(S) for k in range(n+1) for S in combinations(range(n),k)
            if all(i in S or j in S for i,j in E))
def triangles(n,E):
 E=set(E)
 return sum(all(e in E for e in combinations(c,2)) for c in combinations(range(n),3))
cat=[]
for e in range(1,6):
 for n in range(2,e+2):
  shapes={canonical(n,E) for E in combinations(list(combinations(range(n),2)),e) if connected(n,E)}
  for S in sorted(shapes):
   cat.append((e,n,cover(n,S),triangles(n,S),S))
print("connected no-isolate shape counts",dict(sorted(Counter(e for e,*_ in cat).items())))
def unions(r,i=0):
 if r==0:yield ()
 for j in range(i,len(cat)):
  if cat[j][0]>r:break
  for P in unions(r-cat[j][0],j):yield (j,)+P
F={r:list(unions(r)) for r in range(6)}
print("all no-isolate residual components",[(r,len(F[r])) for r in F])
for B,K,limit in [(11,5,28),(10,4,21),(8,4,14)]:
 largest=-1;special=[]
 for r in range(K+1):
  for P in F[r]:
   comps=[cat[i] for i in P]
   v=sum(C[1] for C in comps);cv=sum(C[2] for C in comps);tr=sum(C[3] for C in comps)
   if v>B:continue
   if r<K:assert tr<=1 and r<=4
   for m in range(1+(B-v)//2):
    q=m+r+(tr if r<K else 0);t=m+cv
    u=q*(t+1)//2;largest=max(largest,u)
    if u>limit:
     assert (B,K,u,q,t,m)==(8,4,15,6,4,2)
     special.append((r,m,v,cv,tr,[C[-1] for C in comps]))
 print("exact residual upper",B,K,largest,"exception shapes",special)
 assert largest=={11:28,10:21,8:15}[B]
 if B==8:
  assert {x[0] for x in special}=={3,4}
  # r3 = triangle only and r4 = C4 or paw on four actual sites.
  assert len(special)==3 and all(x[2]<=4 for x in special)
 else:assert not special
# Direct equality-incidence arithmetic (not an assumption of actual graph).
assert 4*4*2-4==28 and 8*4-2*4==24
for a,u in [(2,42),(3,37),(5,28)]:
 d=13-a
 assert not any(4*(u-s)<=d*(s-a) for s in range(a,13))
 print("application",a,u,"forced saturation",u-13,d*d-4*(u-13))
caps=[46,44,41,36,32,27,24,21]+[19]*6
for p in (6,7,8):
 v=max(caps[i]+caps[j] for i in range(14) for j in range(i,14) if i+j>=p)
 S=[(i,j) for i in range(14) for j in range(i,14) if i+j>=p and caps[i]+caps[j]==v]
 print("pure total",p,"max sum",v,"equality splits",S)
assert max(caps[i]+caps[j] for i in range(14) for j in range(i,14) if i+j>=7)==68
