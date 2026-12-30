import json,math,collections
from pathlib import Path
from fractions import Fraction as Q
D=json.load(open(Path(__file__).with_name('FRAMES.json')))
frames=[(tuple(map(Q,g['rows'])),tuple(map(Q,g['columns']))) for g in D]
assert len(frames)==519 and len(set(frames))==519
def primes(n):return [p for p in range(3,n+1,2) if all(p%d for d in range(3,math.isqrt(p)+1,2))]
def counts(B,p):
 if any(x.denominator%p==0 for x in B):return None
 roots=[(-x.numerator*pow(x.denominator,-1,p))%p for x in B]
 if len(set(roots))!=5:return None
 chi=[0]+[-1]*(p-1)
 for t in range(1,p):chi[t*t%p]=1
 d=next(x for x in range(1,p) if chi[x]==-1)
 n1=p+1+sum(math.prod(chi[(x-r)%p] for r in roots) for x in range(p))
 n2=p*p+1+(p-5)
 for y in range(1,(p+1)//2):
  t=d*y*y%p
  vals=[chi[(x*x-t)%p] for x in range(p)]
  n2+=2*sum(math.prod(vals[(x-r)%p] for r in roots) for x in range(p))
 assert (n1*n1+n2)%2==0
 nj=(n1*n1+n2)//2-p
 assert nj%16==0
 return n1,n2,nj


hist=collections.Counter();records=[]
for n,(A,B) in enumerate(sorted(frames)):
 z=0;good=[]
 for p in primes(251):
  x=counts(B,p)
  if x is None:continue
  good.append((p,*x));z=math.gcd(z,x[-1])
  if len(good)>=2 and z in (16,32,64):break
 assert len(good)>=2 and z in (16,32,64)
 hist[z]+=1;records.append([n,z,good])
print('all frames torsion order divides a power of two',dict(sorted(hist.items())))
print('good reductions',sum(len(r[-1]) for r in records),'maximum prime',max(x[0] for r in records for x in r[-1]))
