#!/usr/bin/env python3
"""Independent literal graph controls, no large-order search."""
from itertools import combinations,product
from functools import reduce
from operator import and_,or_
from collections import Counter
from random import Random
rng=Random(676)
def bits(b):
 while b:
  l=b&-b;yield l.bit_length()-1;b-=l
def sub(b):
 x=b
 while True:
  yield x
  if not x:return
  x=(x-1)&b
def clique(x,N):return all((x^(1<<i))&~N[i]==0 for i in bits(x))
def bk(N,R,P,X,owners):
 if not P and not X:
  if R.bit_count()>=2:owners.append(R)
  return
 v=max(bits(P|X),key=lambda i:(P&N[i]).bit_count())
 for i in list(bits(P&~N[v])):
  a=1<<i;bk(N,R|a,P&N[i],X&N[i],owners);P^=a;X|=a
def model(n,edges):
 V=(1<<n)-1;N=[0]*n
 for i,j in edges:N[i]|=1<<j;N[j]|=1<<i
 E=[(1<<i)|(1<<j) for i in range(n) for j in bits(N[i]) if j>i]
 B=[e for e in E if reduce(and_,(N[i] for i in bits(e)))==0]
 bare=[reduce(or_,(e^(1<<i) for e in B if e>>i&1),0) for i in range(n)]
 P=sum(1<<i for i in range(n) if N[i]==bare[i])
 own=[];bk(N,0,V,0,own)
 bank=[not any(o&S==o for o in own) for S in range(V+1)]
 ed=lambda b:sum(e&b==e for e in E)
 return V,N,E,B,P,own,bank,ed

# Independent physical trace-incidence proof on original owners, actual selected S.
def runthin(n,edges,forced=None,verbose=False):
 V,N,E,B,P,own,bank,ed=model(n,edges)
 count=Counter()
 # No use of full B-bipartition in this particular exchange theorem.
 Us=[U for U in sub(V) if not any(e&U==e for e in B)]
 if forced is not None:Us=[forced[0]]
 elif len(Us)>48:Us=rng.sample(Us,48)
 for U in Us:
  A=U&P;F=U^A
  C=[S for S in sub(U) if bank[S]]
  s=max(S.bit_count() for S in C);mi=min(ed(S) for S in C if S.bit_count()==s)
  C=[S for S in C if S.bit_count()==s and ed(S)==mi]
  if forced is not None:
   assert forced[1] in C;C=[forced[1]]
  for S in C:
   assert A&S==A
   S0=S^A;b=S0.bit_count();Y=U^S;D=Y.bit_count()
   if not D:continue
   count["nonempty"]+=1
   Tr={y:[o^(1<<y) for o in own if o>>y&1 and o&(S|(1<<y))==o] for y in bits(Y)}
   assert all(Tr.values())
   Ct={y:N[y]&S0 for y in bits(Y)}
   c={y:Ct[y].bit_count() for y in bits(Y)}
   Hedges=[e for e in E if e&S0==e]
   cover=min((i for i in sub(S0) if all(i&e for e in Hedges)),key=int.bit_count)
   t=cover.bit_count()
   groups={}
   for y,ts in Tr.items():
    for C0 in ts:groups.setdefault(C0,[]).append(y)
   q=len(groups)
   for C0,G in groups.items():
    Y0=sum(1<<y for y in G)
    assert not ed(Y0)
    assert bank[(S^cover)|Y0]
    assert len(G)<=t and sum(len(Tr[y])==1 for y in G)<=1
    count["trace_groups"]+=1
    if len(G)>1:count["repeated_trace"]+=1
   assert 2*D<=q*(t+1)
   count["A_inequality"]+=1
   low=[Ct[y] for y in c if c[y]==2];m=len(low)
   lowmask=reduce(or_,low,0);assert lowmask.bit_count()==2*m
   R=S0^lowmask;r=ed(R);n3=sum(v==3 for v in c.values());L=sum(max(0,v-4) for v in c.values())
   T=sum((N[i]&F).bit_count() for i in bits(S0))-4*D
   assert T==2*r-n3+L and T>=r+L
   if T==r:
    count["equality_T_r"]+=1
    assert L==0 and n3==r
    for y,ts in Tr.items():
     if c[y]==4:
      assert not reduce(and_,ts) and all(t0.bit_count()==2 for t0 in ts)
      count["equality_c4_no_common"]+=1
     if c[y]==3 and len(ts)==2:
      assert (ts[0]&ts[1]).bit_count()==1
      count["equality_c3_repeated_incidence"]+=1
    assert q<=m+r
   for y,ts in Tr.items():
    if c[y]==3 and len(ts)==2:
     assert (ts[0]&ts[1]).bit_count()==1
     count["actual_overlap_c3"]+=1
   if verbose:print("targeted S",list(bits(S)),"Y",list(bits(Y)),"q,t",q,t,"T,r",T,r,"traces",Tr)
 return count
total=Counter();hosts=0
for n in range(1,10):
 E=list(combinations(range(n),2))
 if n<=5:graphs=([E[i] for i in bits(raw)] for raw in range(1<<len(E)))
 else:graphs=([e for e in E if rng.random()<p] for p in (.2,.45,.7) for _ in range(60))
 for g in graphs:
  total+=runthin(n,g);hosts+=1
# 3-contact repeated-incidence physical selected bank: H path, holder sees all three.
rep=[(0,1),(1,2),(3,0),(3,1),(3,2)]
z=runthin(4,rep,forced=(15,7),verbose=True)
assert z["actual_overlap_c3"]==1;total+=z;hosts+=1
# A four-contact two-disjoint-pair sharp group fixture, for the trace multiplicity bound.
eq=[(0,1),(2,3)]+[(y,x) for y in (4,5) for x in range(4)]
z=runthin(6,eq,forced=(63,15),verbose=True)
assert z["repeated_trace"]==2;total+=z;hosts+=1
print("independent literal hosts",hosts,dict(total))
assert total["A_inequality"] and total["actual_overlap_c3"] and total["equality_T_r"]
print("ALL physical trace checks passed")
