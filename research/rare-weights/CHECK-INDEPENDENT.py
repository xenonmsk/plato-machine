from math import comb,gcd
from itertools import product
from fractions import Fraction as F
from collections import Counter,defaultdict
from random import Random
rng=Random(882703);Ct=Counter()
def ck(v,k):assert v,k;Ct[k]+=1
def mul(xs):
 z=1
 for x in xs:z*=x
 return z
Q=2**8*3**6;lp=5;S=(11,13);E=(17,19);pr=(lp,*S,*E);M=mul(pr);J=1;T=(2,3,4);O=(6,7,8,9)
assert gcd(Q,M)==1 and min(S)>max(O+T)
cases=[((1,1,1),(1,1,1,1)),((2,1,2),(0,1,2,1)),((2,2,2),(2,0,1,2)),((3,1,2),(0,0,1,1)),((1,2,1),(1,2,1,0)),((2,3,2),(1,1,0,0))]
D=Counter();N=Counter();tags=Counter()
for t in range(M):
 n=Q*(t+2*M);l=n%lp
 if l==J or any(n%p==J for p in S):continue
 hi=tuple(n%p for p in S);extra=tuple(n%p for p in E)
 lowT=tuple(int(l==h%lp) for h in T);lowO=tuple(int(l==h%lp) for h in O)
 y=tuple(hi.count(h) for h in T);v=tuple(extra.count(h) for h in T);other=tuple(hi.count(h)+o for h,o in zip(O,lowO))
 for i,(c,k) in enumerate(cases):
  if any(w>lim for w,lim in zip(other,k)):continue
  if all(u+l0<=cap for u,l0,cap in zip(y,lowT,c)):D[i,l]+=1
  if all(u+v0<=cap for u,v0,cap in zip(y,v,c)):
   N[i,l]+=1
   tag=tuple((p,r) for p,r in zip(S+E,hi+extra) if r in T)
   ck(len({p for p,h in tag})==len(tag),'actual_disjoint_tags')
   tags[i,l,tag]+=1
def dp_other(rem,caps):
 # count allowed assignments ignoring selected tagged columns
 if any(c<0 for c in caps):return 0
 d={(0,)*len(O):1}
 for p in rem:
  nxt=Counter()
  for v,c in d.items():
   nxt[v]+=c*(p-1-len(T)-len(O))
   for j in range(len(O)):
    if v[j]<caps[j]:
     vv=list(v);vv[j]+=1;nxt[tuple(vv)]+=c
  d=nxt
 return sum(d.values())
def bits(ps):
 for x in product((0,1),repeat=len(ps)):yield x,mul(v if b else 1-v for v,b in zip(ps,x))
def nocoll(ps,rc):return mul((1-p)**rc+rc*p*(1-p)**(rc-1) for p in ps)
sp=[F(1,p-len(T)) for p in S];ep=[F(1,p-len(T)+1) for p in E];Cs=nocoll(sp,3);Ce=nocoll(ep,3)
norm=mul(p-1 for p in S)*mul(E)
for i,(c,k) in enumerate(cases):
 for l in range(lp):
  if l==J:continue
  loT=tuple(int(l==h%lp) for h in T);loO=tuple(int(l==h%lp) for h in O);caps=tuple(h-o for h,o in zip(k,loO))
  exact=0
  for (j,m,tag),actual in tags.items():
   if j!=i or m!=l:continue
   td=dict(tag)
   ck(all(sum(v==h for v in td.values())<=cap for h,cap in zip(T,c)),'tag_literal_caps')
   rem=[p for p in S if p not in td]
   cc=dp_other(rem,caps)*mul(1 if p in td else p-len(T) for p in E)
   ck(cc==actual,'actual_tag_DP_count');exact+=cc
  ck(exact==N[i,l],'tag_partition')
  W0=F(dp_other(S,caps),mul(p-1-len(T) for p in S))
  if not W0:ck(not D[i,l] and not N[i,l],'infeasible_LOW');continue
  for tagpat in product([None]+list(T),repeat=len(S)):
   rem=[p for p,x in zip(S,tagpat) if x is None]
   W=F(dp_other(rem,caps),mul(p-1-len(T) for p in rem))
   fac=mul(F(p-1-len(T),p-1-len(T)-len(O)) for p,x in zip(S,tagpat) if x is not None)
   ck(W0<=W<=W0*fac,'literal_W0_restore_delete')
  targetcaps=tuple(cap-l0 for cap,l0 in zip(c,loT));choices=[[ (x,w) for x,w in bits(sp) if sum(x)<=cap] for cap in targetcaps]
  denprod=mul(sum(w for x,w in s) for s in choices);den_nc=F(0)
  for xs in product(*choices):
   if all(sum(x[0][j] for x in xs)<=1 for j in range(len(S))):den_nc+=mul(x[1] for x in xs)
  ck(den_nc>=denprod*Cs,'conditional_no_collision_decreasing')
  ck(F(D[i,l],norm)>=W0*den_nc/Cs,'same_LOW_den_lower')
  np=mul(sum(w for x,w in bits(sp+ep) if sum(x)<=cap) for cap in c)
  fac=mul(F(p-1-len(T),p-1-len(T)-len(O)) for p in S)
  ck(F(N[i,l],norm)<=W0*fac*np/(Cs*Ce),'same_LOW_num_upper')
print('independent literal LOW collisions, actual CRT and target tag DP',M,dict(sorted(Ct.items())),flush=True)
# Verify actual divisor lower on integer n−h, not only abstract root hits.
def primes_to(n):
 a=bytearray(b'\x01')*(n+1);a[:2]=b'\x00\x00'
 for p in range(2,int(n**.5)+1):
  if a[p]:a[p*p:n+1:p]=b'\x00'*(((n-p*p)//p)+1)
 return [p for p in range(n+1) if a[p]]
pp=primes_to(int((3*Q*M)**.5)+5)
def tau(n):
 z=1
 for p in pp:
  if p*p>n:break
  j=0
  while n%p==0:n//=p;j+=1
  if j:z*=j+1
 return z*(2 if n>1 else 1)
for _ in range(160):
 n=Q*(rng.randrange(M)+2*M)
 for h in T:
  k=sum((n-h)%p==0 for p in S+E)
  ck(tau(n-h)>=tau(h)*2**k,'actual_divisor_lower')
  if tau(n-h)<=h+2:
   cap=0
   while tau(h)*2**(cap+1)<=h+2:cap+=1
   ck(k<=cap,'actual_pass_needs_high_cap_exact')
# Independent rate interval in rational arithmetic, using log range reduction.
def log_small(x):
 assert 1<=x<=2
 z=(x-1)/(x+1);N=72;s=sum((2*z**(2*i+1)/F(2*i+1) for i in range(N)),F(0))
 return s,s+2*z**(2*N+1)/(F(2*N+1)*(1-z*z))
L2=log_small(F(2))
def log(x):
 if x<1:
  a,b=log(1/x);return -b,-a
 m=0
 while x>2:x/=2;m+=1
 a,b=log_small(x);return a+m*L2[0],b+m*L2[1]
def rate(b,rho):
 k0=b/L2[1];k1=b/L2[0]
 if k1<=rho:return F(0),F(0)
 assert k0>rho
 return k0*log(k0/rho)[0]-k1+rho,k1*log(k1/rho)[1]-k0+rho
for b,g,r,e,ex,rare in [(F(1,2),F(49,100),F(101,200),F(1,2000),F(455,1000),F(44,100)),(F(9,10),F(9,100),F(181,200),F(1,1000),F(82,100),F(1,100))]:
 I=rate(b,r);I0=rate(b,F(1,2))
 ck(I0[0]>I[1]+3*e and g-I[1]-e>rare and b-I[1]-2*e>ex and g+r<1,'strict_directed_rates')
 print('independent directed intervals',str(b),int(I[0]*10**9),int(I[1]*10**9)+1,int(I0[0]*10**9),int(I0[1]*10**9)+1,flush=True)
# Direct independent hypergeometric double-count and weight concentration.
for n in range(2,34):
 for r in range(1,n):
  for k in range(n-r+1):
   exact=F(comb(n-k,r),comb(n,r));alt=mul(F(n-k-j,n-j) for j in range(r))
   ck(exact==alt,'hypergeom')
# disjoint support can pay arbitrarily rare mass; not actual n.
for t in range(1,11):
 prob=F(1,10**t);W=1/prob
 ck(prob*W==1 and prob*W*W==1/prob,'rare_weight_control')
 ck(prob*(prob*W**2)>=F(1,2)**2,'normalized_weight_obstruction')
# arbitrary positive rational law/weights, pointwise cutoff bound and Cauchy
for _ in range(500):
 m=rng.randrange(3,12);raw=[rng.randrange(1,35) for i in range(m)];p=[F(x,sum(raw)) for x in raw]
 Z=[rng.randrange(0,20) for i in range(m)];W=[F(rng.randrange(0,20),rng.randrange(1,7)) for i in range(m)]
 mu=sum(a*w for a,w in zip(p,W));nu=sum(a*z*w for a,z,w in zip(p,Z,W));E2=sum(a*w*w for a,w in zip(p,W))
 for cut in (1,3,7):
  mass=sum(a for a,z in zip(p,Z) if z<cut);wrare=sum(a*w for a,z,w in zip(p,Z,W) if z<cut)
  ck(nu>=cut*(mu-wrare) and wrare*wrare<=mass*E2,'actual_weight_Cauchy')
  if mu and nu<=mu/2:ck(mass*E2>=((1-F(1,2*cut))*mu)**2,'normalized_weight_obstruction')
print('ALL independent controls pass',dict(sorted(Ct.items())),flush=True)
