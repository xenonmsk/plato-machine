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

# This study J/Q simplicity via no rational elliptic factor decomposition at one simultaneous good prime.
exact_ids=[2,42,46,48,54,56,67,84,127,144,166,173,192,194,198,215,225,247,261,263,269,292,293,299,309,334,335,343,350,382,401,414,429,442,444,495,498,513,515,516]
records=[];unpaid=[]
for n in exact_ids:
 A,B=sorted(frames)[n]
 for p in primes(251):
  x=counts(B,p)
  if x is None:continue
  n1,n2,nj=x;a1=p+1-n1;num=n2-p*p-1+a1*a1
  assert num%2==0
  a2=num//2;D=a1*a1-4*(a2-2*p)
  if D<0 or math.isqrt(D)**2!=D:
   # Independent direct Fp^2 multiplication and square multiplicity, not the norm-factor formula.
   chi={v*v%p for v in range(1,p)};d=next(v for v in range(1,p) if v not in chi)
   def pm(z,w):return ((z[0]*w[0]+d*z[1]*w[1])%p,(z[0]*w[1]+z[1]*w[0])%p)
   root=[(-x.numerator*pow(x.denominator,-1,p))%p for x in B]
   sc=collections.Counter(pm((u,v),(u,v)) for u in range(p) for v in range(p))
   nn=1
   for x in range(p):
    for y in range(p):
     z=(1,0)
     for r in root:z=pm(z,((x-r)%p,y))
     nn+=sc[z]
   assert nn==n2
   records.append([n,p,n1,n2,a1,a2,D]);break
 else:unpaid.append(n)
print('J/Q simple by actual good reduction',len(records),'unpaid',unpaid)
print('certificates',json.dumps(records,separators=(',',':')))

