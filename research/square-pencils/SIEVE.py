import numpy as np,math,itertools,json
H=20000
def primes(n):return [p for p in range(3,n+1,2) if all(p%d for d in range(3,math.isqrt(p)+1,2))]
def lag(u,v):
 return [9*(18*u*u+50*u*v+37*v*v)**2,36*(u*u+13*u*v+16*v*v)**2,36*(9*u*u+53*u*v+64*v*v)**2,4*(3*u*u-25*u*v-48*v*v)**2],[0,20*(u-4*v)*(11*u+19*v)*(u+4*v)*(u+v),36*(3*u+11*v)*(7*u+12*v)*(3*u+4*v)*(u+v),756*(u-v)*(3*u+2*v)*(u+3*v)*(u+2*v)]
def poly(vals,p):
 a=[1]
 for v in vals:
  b=[0]*(len(a)+1)
  for k,z in enumerate(a):b[k]=(b[k]+v*z)%p;b[k+1]=(b[k+1]+z)%p
  a=b
 return a
def mark(u,v,p,a,b,sq):
 A,B=lag(u,v);A=[x%p for x in A];B=[x%p for x in B]
 F=poly(B,p);G=poly([-x for x in A],p)
 test_ab=sq[(a+b)%p]
 results=[]
 for q in (0,1):
  if q:
   ok=test_ab.copy()
   for x in A:ok&=sq[(b+x)%p]
   for x in B:ok&=sq[(a+x)%p]
  else:ok=test_ab&sq[a]&sq[b]&((a!=0)|(b!=0))
  c=[(a*G[i]+b*F[i]+q*(F[i-1]-G[i-1]if i else 0))%p for i in range(5)]
  c0,c1,c2,c3,c4=c;h=(4*c2*c4-c3*c3)%p
  square=(c4!=0)&sq[c4]&((8*c1*c4*c4-c3*h)%p==0)&((64*c0*c4*c4*c4-h*h)%p==0)
  square|=(c4==0)&(c3==0)&(c2!=0)&sq[c2]&((c1*c1-4*c2*c0)%p==0)
  square|=(c4==0)&(c3==0)&(c2==0)&(c1==0)&sq[c0]
  results.append(int(np.count_nonzero(ok&square)))
 return results
def residues(p):
 sq=np.zeros(p,dtype=bool);sq[(np.arange(p,dtype=np.int64)**2)%p]=True
 a=np.arange(p,dtype=np.int64).reshape(p,1);b=np.arange(p,dtype=np.int64).reshape(1,p)
 return [u for u in range(p+1)if any(mark(u if u<p else 1,1 if u<p else 0,p,a,b,sq))]
P={p:residues(p)for p in primes(181)}
print('local counts',[(p,len(z))for p,z in P.items()],flush=True)
# Independent big-int periodic mask (bit i corresponds u=i-H).
N=2*H+1;all_bits=(1<<N)-1
def periodic(pattern,p):
 # replicate by doubling, then truncate exactly
 k=p
 while k<N:
  pattern|=pattern<<k;k*=2
 return pattern&all_bits
masks={}
for p,rs in P.items():
 rows=[]
 for v in range(p):
  us=({x*v%p for x in rs if x!=p} if v else (set(range(1,p)) if p in rs else set()))
  pattern=sum(1<<((r+H)%p)for r in us)
  rows.append(periodic(pattern,p))
 masks[p]=rows
ps=sorted(P,key=lambda p:len(P[p])/(p+1))
surv=[]
counts=[0]*len(ps)
for v in range(1,H+1):
 b=all_bits
 for j,p in enumerate(ps):
  b&=masks[p][v%p];counts[j]+=b.bit_count()
  if not b:break
 else:
  while b:
   u=(b&-b).bit_length()-1-H;b&=b-1
   if math.gcd(u,v)==1:surv.append([u,v])
print('H',H,'primes',ps,'counts',counts,'primitive survivors',surv,flush=True)
assert sorted(surv)==sorted([[1,1],[-2,1],[-1,3],[-11,6],[-27,8],[-11,9],[-17,10],[-26,11],[-19,14],[3102,2479]])
for p in (191,193):
 sq=np.zeros(p,dtype=bool);sq[(np.arange(p,dtype=np.int64)**2)%p]=True
 a=np.arange(p,dtype=np.int64).reshape(p,1);b=np.arange(p,dtype=np.int64).reshape(1,p)
 print('adverse',p,mark(3102%p,2479%p,p,a,b,sq))
