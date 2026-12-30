import json,sys,itertools,math,collections
from fractions import Fraction as Q
def sq(x):
 return x>=0 and math.isqrt(x.numerator)**2==x.numerator and math.isqrt(x.denominator)**2==x.denominator
from pathlib import Path
D=json.load(open(Path(__file__).with_name('FRAMES.json')))
frames={(tuple(map(Q,g['rows'])),tuple(map(Q,g['columns']))):g['source_categories'] for g in D}
assert all(len(a)==4 and len(b)==5 and len(set(a))==4 and len(set(b))==5 and all(x+y>0 and sq(x+y) for x in a for y in b) for a,b in frames)
assert len(frames)==519 and all(min(b)>0 for a,b in frames)
bsets=collections.defaultdict(list)
for a,b in frames:bsets[b].append(a)


# This study rational NS upper for literal genus17 cover from exact Frobenius separations of 15 elliptic factors.
# Extract rationally isogenous types only; J genus2 contribution and possible cross hom bounded abstractly.
exact_ids=[2,42,46,48,54,56,67,84,127,144,166,173,192,194,198,215,225,247,261,263,269,292,293,299,309,334,335,343,350,382,401,414,429,442,444,495,498,513,515,516]
def primes(n):return [p for p in range(3,n+1,2) if all(p%d for d in range(3,math.isqrt(p)+1,2))]
def tr(e,p):
 e=[x%p for x in e]
 if len(set(e))<3:return None
 chi=[0]+[-1]*(p-1)
 for z in range(1,p):chi[z*z%p]=1
 return -sum(math.prod(chi[(x-r)%p] for r in e) for x in range(p))
import hashlib
recs=[];hist=collections.Counter();maxp=0
for n in exact_ids:
 A,B=sorted(frames)[n]
 rr=[Q(math.isqrt(b.numerator),math.isqrt(b.denominator)) for b in B];assert all(x*x==b for x,b in zip(rr,B))
 L=math.lcm(*(x.denominator for x in rr));rr=[int(x*L) for x in rr];d=math.gcd(*rr);rr=[x//d for x in rr]
 E=[-x*x for x in rr];fac=[]
 for m in (3,4):
  for ids in itertools.combinations(range(5),m):
   es=[E[i] for i in ids]
   if m==4:
    a=max(es);other=[z for z in es if z!=a];L=math.prod(a-z for z in other);es=[-L//(a-z) for z in other]
   fac.append(es)
 possible=set(itertools.combinations(range(15),2)); proof=[]
 for p in primes(251):
  tt=[tr(es,p) for es in fac]
  gone=sorted((i,j) for i,j in possible if tt[i] is not None and tt[j] is not None and tt[i]!=tt[j])
  for i,j in gone:
   possible.remove((i,j));proof.append([i,j,p,tt[i],tt[j]])
  if gone:
   maxp=max(maxp,p)
   sqcnt=collections.Counter(z*z%p for z in range(p))
   for j in set(x for t in gone for x in t):
    direct=p+1-(1+sum(sqcnt[math.prod((x-e)%p for e in fac[j])%p] for x in range(p)))
    assert direct==tt[j]
  if not possible:break
 deg=[sum(i in t for t in possible) for i in range(15)];m=1+max(deg);nsupper=18+len(possible)+2*m
 rec=[n,nsupper,len(possible),m,sorted(list(possible)),proof];hist[nsupper]+=1;recs.append(rec)
 assert nsupper<42,(n,nsupper) # every rank lower >=58 -> 17+rho-1 <=57
print('40 full genus17 cover NS upper distribution',dict(sorted(hist.items())),'max separating prime',maxp)
print('possible pairs',[(r[0],r[4]) for r in recs if r[4]])
print('split proof records',sum(len(r[-1]) for r in recs),'digest',hashlib.sha256(json.dumps(recs,separators=(',',':')).encode()).hexdigest())

