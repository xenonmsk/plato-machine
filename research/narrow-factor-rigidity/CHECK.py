import json,sys,random
from fractions import Fraction as F
from math import gcd,lcm,prod,isqrt
from itertools import product,combinations
from collections import defaultdict,Counter
W=360360
P=(2,3,5,7,11,13)
M={k:[k] for k in (1,2,3,4,6,12)}
M.update({5:[5,25],8:[8,16],9:[9,27,81],10:[10,50],18:[18,54,162],20:[20,100],24:[24,48,96],16:[16,32,64,128,256],56:[896,1792,3584,6272,7168,12544,14336,28672,57344],120:[1920,3840,7680,9600,15360,19200,30720,38400,61440,122880,245760]})
H=(1,2,3,4,5,6,8,9,10,12,18,20,24)
def v(n,p):
 assert n
 e=0
 while n%p==0:n//=p;e+=1
 return e
def local(K,p):
 e=max([v(W,p)]+[1+v(d,p) for k in K for d in M[k]])
 if p==2:e=max(e,7)
 q=p**e; md=q//(p**v(W,p)); allowed=[{p**v(d,p) for d in M[k]} for k in K]
 res=defaultdict(list)
 for t in range(md):
  n=(t*W)%q
  if p==2 and (16 if n%16==0 else 56 if n%128==56 else 120)!=K[-1]:continue
  s=tuple(gcd(q,n-k) for k in K)
  if all(a in b for a,b in zip(s,allowed)):res[s].append(n)
 return q,res
def states(extra):
 K=H+(extra,);qs,L=zip(*(local(K,p) for p in P))
 for tup in product(*(a.items() for a in L)):
  ss,classes=zip(*tup)
  ds=tuple(prod(z) for z in zip(*ss))
  if not all(d in M[k] for k,d in zip(K,ds)):continue
  yield K,ds,qs,classes
# Independent menu-product generator: pivot on the largest valuation, never enumerate
# simultaneous local hit products as states() does.
def states2(extra):
 K=H+(extra,)
 qs=tuple(p**max([v(W,p),7 if p==2 else 1]+[1+v(d,p) for h in K for d in M[h]]) for p in P)
 D_cache={}
 for ds in product(*(M[h] for h in K)):
  L=[]
  for p,q in zip(P,qs):
   ee=tuple(v(d,p) for d in ds)
   key=(p,ee)
   if key not in D_cache:
    e=max(ee);l=ee.index(e);r=K[l]%(p**e);step=p**e
    # r modulo step is necessary; test valuation exact at pivot and all others
    L0=tuple(a for a in range(r,q,step) if a%p**v(W,p)==0 and
      (p!=2 or (16 if a%16==0 else 56 if a%128==56 else 120)==extra) and
      all((a-h)%p**e0==0 and (a-h)%p**(e0+1)!=0 for h,e0 in zip(K,ee)))
    D_cache[key]=L0
   A=D_cache[key]
   if not A:break
   L.append(A)
  else:yield K,ds,qs,tuple(L)

def rfree(d,r):
 u=prod(p**(v(d,p)//r) for p in P);return d//(u**r),u
pairs=Counter();classes=Counter();survs=Counter();examples=set()
for ex in [16,56,120]:
 def canon(v):return {ds:tuple(tuple(sorted(set(A))) for A in cs) for K,ds,qs,cs in v}
 A=canon(states(ex));B=canon(states2(ex));assert A==B
 print("independent local and menu-pivot profile equality",ex,len(A))
 assert len(A)=={16:100,56:180,120:135}[ex]
 for ds,cs in A.items():
  K=H+(ex,)
  for r in range(3,18):
   for (h,d),(j,e) in combinations(zip(K,ds),2):
    if h>j:h,j,d,e=j,h,e,d
    c,u=rfree(d,r);cc,w=rfree(e,r)
    if c!=cc:continue
    pairs[(r,ex)]+=1
    den=c*gcd(u,w)**r
    if (j-h)%den:continue
    diff=(j-h)//den;g=gcd(u,w);U,V=u//g,w//g
    if U==V:continue
    classes[r,ex]+=1
    # unequal parity impossible for r>=3 by mod2 polynomial equality
    # or Newton sum at r/2 if r power of 2; separately verified below.
    if U%2!=V%2:continue
    assert U%2==V%2==1
    if diff%(2**r):continue
    survs[r,ex]+=1
    examples.add((r,ex,h,d,j,e,c,u,w,diff))
assert max(d for ds in M.values() for d in ds)<2**18
assert sum(pairs.values())==2883 and classes==pairs
assert survs=={(3,16):40,(3,56):72,(3,120):54}
assert len(examples)==6
assert all(r==3 and K==8 and (h,d,j,e) in [(1,1,9,27),(2,2,18,54)] for r,ex,h,d,j,e,c,u,w,K in examples)
print("same r-power class",sorted(pairs.items()),"total",sum(pairs.values()))
print("c*g^r divides lag diff, U neq V",sorted(classes.items()))
print("remaining after 2-adic",sorted(survs.items()),"total",sum(survs.values()))
print("distinct remaining",sorted(examples))
# For r=3, K=8, all differences are even and nonzero: product of
# 3 even integers of abs2, so distinct 3-value other root set impossible.
assert {x for x in range(-8,9) if x and 8%x==0 and x%2==0 and abs(x)*2*2<=8}=={-2,2}
print("remaining actual squarefree cubic pairs excluded by 3 distinct cross values in a two-slot set")

# Directed finite modular checks of the general parity lemma for catalogue r.
for r in range(3,18):
 if r&(r-1):
  from math import comb
  assert any(comb(r,j)%2 for j in range(1,r))
 elif r==4:
  assert {x*x%8 for x in range(1,8,2)}=={1}
  for vv in range(0,8,2):assert len({(vv*x)**2%8 for x in range(1,8,2)})==1 and 4*(vv*vv)%8==0
 else:
  j=r//2;a=r.bit_length()-1;mod=2**(a+1)
  assert j>=a+1
  assert all(pow(x,j,mod)==1 for x in range(1,mod,2))
  assert all(pow(x,j,mod)==0 for x in range(0,mod,2))
print("mod2 and Newton parity checks r3..17 passed")

# Actual method adverse: construct two wide cubic heads on one exact profile.
N=24975769961747404800
K=(1,2,3,4,5,6,8,9,10,12,18,20,24,16)
ds=(1,2,3,4,5,6,8,27,10,12,18,20,24,16)
cert=[[2, []], [3, []], [5, []], [11, []], [127, []], [239, []], [317, []], [331, []], [337, []], [347, []], [349, []], [443, []], [1163, []], [1237, []], [3019, []], [44533, [2, [[2, 2], [3, 2], [1237, 1]]]], [267199, [6, [[2, 1], [3, 1], [44533, 1]]]], [151831549, [2, [[2, 2], [3, 2], [11, 1], [127, 1], [3019, 1]]]], [7638361701211, [12, [[2, 1], [3, 3], [5, 1], [239, 1], [443, 1], [267199, 1]]]], [223903556005517, [2, [[2, 2], [317, 1], [1163, 1], [151831549, 1]]]]]
proved=set()
for p,pr in cert:
 if not pr: assert p>1 and all(p%d for d in range(2,isqrt(p)+1))
 else:
  a,fac=pr
  assert prod(q**e for q,e in fac)==p-1 and all(q in proved for q,e in fac)
  assert pow(a,p-1,p)==1 and all(gcd(pow(a,(p-1)//q,p)-1,p)==1 for q,e in fac)
 proved.add(p)
assert N%W==0 and N%16==0
for h,d in zip(K,ds):
 assert (N-h)%d==0 and gcd((N-h)//d,W)==1
p=(331,337,223903556005517);q=(347,349,7638361701211)
assert set(p+q)<=proved and len(set(p+q))==6
assert N-1==prod(p) and N-9==27*prod(q)
assert (max(p)-min(p))**12>N and (max(q)-min(q))**12>N
print("wide same cubic-class ACTUAL NONWINNER",N,"h1 factors",p,"h9 d=27 factors",q,"tau",8,32)
a=1441440;n=a**3;cube=(11467,1441439,181193923)
assert prod(cube)==n-1 and all(all(p%d for d in range(2,isqrt(p)+1)) for p in cube)
assert n%W==0 and (max(cube)-min(cube))**9>n
print("wide literal cube ACTUAL NONWINNER",n,"n−1 factors",cube,"tau",8)


# Genuine permitted square/twin boundary.
a=6846840;n=a*a
p,q=a-1,a+1
assert n==46879217985600 and n%W==0 and p*q==n-1
assert all(all(x%d for d in range(2,isqrt(x)+1)) for x in (p,q))
print("actual square boundary",n,p,q)
