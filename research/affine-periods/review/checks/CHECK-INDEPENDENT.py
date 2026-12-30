from math import gcd,lcm,prod,factorial
from fractions import Fraction as F
from collections import Counter
from itertools import product,combinations
import random,json
rng=random.Random(722)
C=Counter()
def v(n,p):
 assert n
 a=0
 while n%p==0:n//=p;a+=1
 return a
def fval(n,p):
 ans=0
 while n:n//=p;ans+=n
 return ans
def primes(n):
 ans=[]
 q=2
 while q*q<=n:
  if n%q==0:
   ans.append(q)
   while n%q==0:n//=q
  q=3 if q==2 else q+2
 if n>1:ans.append(n)
 return ans
def logfloor(n,p):
 e=0
 while p**(e+1)<=n:e+=1
 return e
# Use actual integer prime-power cash stock and integer gcd with clocks.
# No author exponent recursion; divide exactly and examine all recorded raw values.
def direct(N,L,F0,p,w):
 offs=list(range(-L,0))+list(range(1,F0+1))
 assert N>L and v(N,p)+w>=0
 x=p**(v(N,p)+w);raw=[];mark_g=None;Q=None;pay=None
 for r in range(-L,F0+1):
  g=gcd(x,N+r);x//=g
  if r==0:mark_g=g;Q=v(N//g,p);pay=x
  else:raw.append(g)
 assert all(p**v(g,p)==g for g in raw+[mark_g,x,pay])
 return tuple(v(g,p) for g in raw),v(pay,p),Q,v(x,p),v(mark_g,p)
def reps(p,e,a,L,F0,w):
 # Full p-adic valuation prefix tree up to a deliberately overpaid
 # depth, followed by additional root depths for active terminal leaves.
 H=L+F0+1;K=logfloor(H,p)
 cap=max(e,K+1)+fval(H,p)+abs(w)+K+6
 ans=[]
 def run(b,r):
  M=p**b
  roots=[j for j in range(-L,F0+1) if (r+j)%M==0]
  if not roots:
   N=r+(H+2)*M
   ans.append((N,b))
   return
  if b==cap:
   assert len(roots)==1
   j=roots[0]
   for d in [b,b+1,b+3,b+8]:
    N=p**d*(H+1 if (H+1)%p else H+2)-j
    if N>L:ans.append((N,d))
   return
  # all p digits: each root-free child is an entire cylinder.
  for d in range(p):run(b+1,r+d*M)
 run(e,a%(p**e))
 return ans
def finite_period(vals,p,e,cap):
 def chk(d):
  seen={}
  for n,V in vals:
   r=n%p**d;out=V[:3]
   if r in seen and seen[r]!=out:return False
   seen[r]=out
  return True
 return next((d for d in range(e,cap+1) if chk(d)),None)
def exact_closed(p,e,N,L,F0,w):
 M=p**e
 hit=[j for j in range(-L,F0+1) if (N+j)%M==0]
 assert len(hit)<=1
 if not hit:return e,None,0
 j=hit[0]
 if j==0:return max(e,fval(L,p)-w),j,0
 S=max(0,v(N,p)+w-sum(v(N+r,p) for r in range(-L,j)))
 return max(e,S),j,S
# Cover shallow and deep, positive and negative numerator valuations,
# all-lifts-exit guard, and exact one-shorter counterexamples.
for i in range(3300):
 p=rng.choice([2,3,5,7,11,13,17,19,23]);L=rng.randrange(0,23);F0=rng.randrange(0,19);H=L+F0+1
 e=rng.randrange(0,6);M=p**e
 a=(rng.randrange(-F0,L+1)%M if rng.randrange(4) else rng.randrange(M))
 nu_min=e if a==0 else v(a,p)
 w=rng.randrange(-nu_min,27)
 R=reps(p,e,a,L,F0,w)
 V=[(n,direct(n,L,F0,p,w)) for n,b in R]
 C['primary_cases']+=1;C['cylinder_samples']+=len(V)
 fp=len({x[3] for n,x in V})==1
 if fp:
  Z=e if p>H else fval(H,p)+max(e,logfloor(H,p)+1)
  z=finite_period(V,p,e,Z);assert z is not None
  C['fixed_exit']+=1
  C['sharpened_period_classes']+=1
  if z>e:C['genuinely_variable_words']+=1
  if e and M>H:
   z0,j,S=exact_closed(p,e,V[0][0],L,F0,w);assert z==z0
   C['deep_fixed_exit']+=1
   if z>e:
    assert j is not None
    d0=e;d1=z;N0=p**d0*(1+p)-j;N1=p**d1*(1+p)-j
    while N0<=L:N0+=p**(d0+1)
    while N1<=L:N1+=p**(d1+1)
    low=direct(N0,L,F0,p,w);high=direct(N1,L,F0,p,w)
    if j==0:
     assert low[2]==e and high[2]==z and low[1]==high[1]==0
     assert fval(L,p)-sum(low[0][:L])==z-e
     assert L>=p and low[0][L-p]==0 and high[0][L-p]==1
     C['center_invoice']+=1
    else:
     idx=L+j if j<0 else L+j-1
     assert low[0][idx]==e and high[0][idx]==z and low[3]==high[3]==0
     lo_after=sum(low[0][idx+1:])+(low[4] if j<0 else 0)
     hi_after=sum(high[0][idx+1:])+(high[4] if j<0 else 0)
     assert lo_after-hi_after==z-e and z-e<=fval(F0-j,p)
     C['noncentral_invoice']+=1
 else:C['variable_exit']+=1
 # minimum p raw from complete tested cylinder list must never exceed retained depth.
 for j in range(L+F0):
  r=j-L if j<L else j-L+1
  assert min(x[0][j] for n,x in V)<=e
  assert min(x[0][j] for n,x in V)<=min(e,v(a+r,p)) if a+r!=0 else True
  C['primary_minimum']+=1
# Exact parameter-independent whole axis proof controls, including p>max(L,F) not p>H.
for p in [2,3,5,7,11,13,17,19,23]:
 for i in range(80):
  L=rng.randrange(p);F0=rng.randrange(p);w=rng.randrange(1,10)
  # stock w survives when center has huge p-depth and all nonzero offsets units.
  assert direct(p**(w+2),L,F0,p,w)[3]==w
  for r in range(-L,F0+1):
   if r:
    N=p**(w+2)-r
    assert direct(N,L,F0,p,w)[3]==0
    assert direct(N,L,F0,p,0)[:4]==((0,)*(L+F0),0,0,0)
    C['whole_missing_clock']+=1
# Same-row common CRT minima for general integer links: choose all relevant
# primes independently, then construct one high integer realizing actual full minimum.
def crt(a,m,b,n):
 assert gcd(m,n)==1
 return a+m*((b-a)*pow(m,-1,n)%n)
def full_link(N,L,F0,a,q):
 assert N%q==0 and N>L
 x=a*(N//q);raw=[];C0=Q=None
 for r in range(-L,F0+1):
  g=gcd(x,N+r);x//=g
  if r==0:C0=x;Q=N//g
  else:raw.append(g)
 return raw,C0,Q,x
for i in range(130):
 pset=[2,3,5,7,11];L=rng.randrange(0,10);F0=rng.randrange(0,10)
 if L+F0==0:continue
 a=prod(p**rng.randrange(0,4) for p in pset)
 q=prod(p**rng.randrange(0,3) for p in pset)
 g=gcd(a,q);a//=g;q//=g
 M=lcm(q,prod(p**rng.randrange(0,3) for p in pset))
 N0=rng.randrange(M//q)*q
 relevant=sorted(set(primes(a*q*factorial(max(1,L))*M)))
 local={}
 for p in relevant:
  e=v(M,p);w=v(a,p)-v(q,p)
  R=reps(p,e,N0,L,F0,w)
  local[p]=[(N,b,direct(N,L,F0,p,w)) for N,b in R]
 for idx in range(L+F0):
  m=M;n=N0;gmin=1
  # Merge at prime powers each separately; preserve all remaining M coordinates.
  n=0;m=1
  for p,rows in local.items():
   N,b,V=min(rows,key=lambda x:x[2][0][idx])
   h=V[0][idx];gmin*=p**h
   # Known finite depth controlling all actual nonzero clocks incl central.
   d=max(v(N+r,p) for r in range(-L,F0+1))+1
   d=max(d,v(M,p),b)
   mod=p**d
   n=crt(n,m,N%mod,mod);m*=mod
  N=n+m*(L+3)
  assert N%M==N0 and N%q==0
  raw,C0,Q,U=full_link(N,L,F0,a,q)
  assert raw[idx]==gmin and M%gmin==0 and (N+(idx-L if idx<L else idx-L+1))%gmin==0
  C['same_row_full_crt_minimum']+=1
  if gmin==1:C['actual_core_one_adverse']+=1
# Independent odd primitive parity automaton with exact reachability.
for Rpar in (0,1):
 live={(0,1,'')};valid=set()
 for j in range(1,15):
  new=set()
  for a,b,W in live:
   for c in ('A','D'):
    if not W and c!='A':continue
    if b!=1:continue
    a1,b1=((a+1)%2,(b+Rpar-a-1)%2) if c=='A' else (a,(b-a)%2)
    if c=='A':valid.add(W+c)
    new.add((a1,b1,W+c))
  live=new
 assert valid==({'A'} if Rpar==0 else {'A','AA'})
 C['odd_parity_words']+=len(valid)
# Carry correction: K/s <6 after A, W=1+K/s<7.
# Test exact induction envelope for s up to 6, post-divide v<3.
for den in range(1,40):
 for num in range(0,3*den):
  vv=F(num,den)
  for k in (0,1,2,3):
   K=3+(5+k)*vv+F(k*(k-1),2);s=vv+k
   assert K<=6+4*s
   if k:assert K/s<6 and 1+K/s<7
   C['carry_envelope']+=1
# Explicit abstract grammar illustration (NOT actual high tape):
# independent test shows W<6 does not follow from slope/run carry bound alone.
s=F(0);K=F(-1);Wmax=F(0)
for _ in range(20):
 for j in range(3):
  K+=s;s+=1;Wmax=max(Wmax,1+K/s)
  assert 1+K/s<7
 K=(K+s)/2;s/=2
assert Wmax>6
print('Abstract carry grammar W reaches',Wmax,'(not real accepting tape)')
# Exact Jacobsthal gap via inclusion residues, independent of prime-depth stock.
for P in combinations([2,3,5,7,11,13],3):
 D=prod(P);run=0;longest=0
 for n in range(2*D):
  if all(n%p for p in P):run=0
  else:run+=1;longest=max(longest,run)
 units=[n for n in range(D) if gcd(n,D)==1];gap=max((units[(i+1)%len(units)]-x)%D for i,x in enumerate(units))
 assert longest+1==gap
 H=2*gap-1;W_H=prod(primes(factorial(H)))*lcm(*range(1,H+1));assert W_H<=factorial(H)**2
 C['jacobsthal_sets']+=1
# Exact common low/deep digit distribution and frequencies for distinct primes.
for i in range(80):
 ps=rng.sample([2,3,5,7],rng.randint(2,3));E=[rng.randrange(1,5) for p in ps];T=[e+rng.randrange(1,4) for e in E]
 Delta=prod(p**e for p,e in zip(ps,E));M=prod(p**(t-e) for p,e,t in zip(ps,E,T))
 A=[rng.randrange(0,10)*p**e for p,e in zip(ps,E)]
 hist=Counter()
 for h in range(M):
  values=tuple(min(t,v(a+h*Delta if a+h*Delta else p**t,p)) for p,t,a in zip(ps,T,A))
  hist[values]+=1
 for z,k in hist.items():
  expected=F(M)
  for p,e,t,x in zip(ps,E,T,z):
   expected*=F(1,p**(t-e)) if x==t else F(p-1,p**(x-e+1))
  assert expected==k
 assert sum(hist.values())==M
 C['joint_actual_digit_arithmetic']+=1
# Literal real A-D...P-A controls on all exact retained congruence reps,
# calculate slope denominator via sequential reduced Fraction, not predicted label.
for name,a,q,L,F0,Qmod,N0,cong in [
 ('noncenter',24,7,2,0,1848,154,[(2,8),(1,3),(0,7),(0,11)]),
 ('center',105,22,4,0,12113640,7383552,[(0,8),(6,9),(2,5),(1,7),(0,11),(0,19),(0,23)])]:
 assert all(N0%m==b for b,m in cong)
 for k in range(100,164):
  N=N0+k*Qmod
  x=(a-q)*N//q+L+1-4
  s=F(a-q,q);raw=[]
  for r in range(-L-1,F0+2):
   g=gcd(x,N+r)
   if r==-L-1 or r==F0+1:
    assert g==1;x+=N+r+4;s+=1
    if r==-L-1:assert x==a*N//q
   else:
    assert g>1;x//=g
    if r==0:
     assert (s.numerator,s.denominator)==(x,N//g)
     assert x==1;s=F(0)
    else:
     raw.append(g)
     old=s;s/=g
     if r<0:assert s.denominator%old.denominator==0 and abs(r)%(s.denominator//old.denominator)==0
  C['literal_link_controls']+=1
  assert raw==([8,3] if v(N-2,2)==3 else [16,3]) if name=='noncenter' else raw==([4,3,5,7] if v(N,2)==3 else [4,3,10,7])
print(json.dumps(dict(C),sort_keys=True,indent=2))
