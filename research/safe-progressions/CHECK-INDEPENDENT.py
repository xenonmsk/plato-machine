from fractions import Fraction as F
from itertools import product, combinations
from math import comb,gcd
from random import Random
from collections import defaultdict
r=Random(707)
def prod(xs):
 t=1
 for x in xs:t*=x
 return t
def primes_under(n):
 return [p for p in range(2,n) if all(p%d for d in range(2,int(p**.5)+1))]
def lnunit(x,n=72):
 z=(x-1)/(x+1);assert 0<=z<=F(1,3)
 lo=2*sum(z**(2*k+1)/F(2*k+1) for k in range(n))
 return lo,lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))
def ln(x):
 x=F(x);k=0
 while x>2:x/=2;k+=1
 while x<1:x*=2;k-=1
 lo,hi=lnunit(x);a,b=lnunit(F(2))
 return (lo+k*a,hi+k*b) if k>=0 else (lo+k*b,hi+k*a)
def rate(b,a):
 lo2,hi2=ln(2);klo,khi=b/hi2,b/lo2
 assert klo>a
 ll=ln(klo/a)[0];hh=ln(khi/a)[1]
 return klo*ll-klo+a,khi*hh-khi+a
assert F(999,1000)*F(984,1000)*F(143,10)>14
lnhi=ln(F(525,8))[1]
assert lnhi<F(21,5)
assert F(9,5)*F(143,10)-15+F(74,5)*lnhi<73
assert F(984,1000*118)>F(1,120)
assert 2**21*1000**10<4289**10 and 2**21*1000**10<4288**10
assert 2**21<10**10
assert 2**52*10000**25<42292**25 and 2**52*59**25<250**25
assert F(999,1000)*F(765,1000)*F(184,10)>14
assert F(8)>F(9,5)*(F(184,10)-F(1403,100))
for b,g,a,eps,beta,z in [(F(1,2),F(49,100),F(505,1000),F(5,10000),F(44,100),F(455,1000)),(F(9,10),F(9,100),F(905,1000),F(1,1000),F(1,100),F(82,100))]:
 I=rate(b,a);J=rate(b,F(1,2))
 assert J[0]-I[1]>3*eps
 assert g-I[1]-eps>beta and b-I[1]-2*eps>z and g+a<1
 print('DIRECTED_RATE',float(I[0]),float(I[1]),float(J[0]),float(J[1]),'slacks',float(g-I[1]-eps-beta),float(b-I[1]-2*eps-z))
print('DIRECTED_DHR',float(F(9,5)*F(143,10)-15+F(74,5)*lnhi),float(F(984,118000)-F(1,120)))
n=0
for e in range(1,41):
 for s in range(1,9):
  probs=[F((j+1)**s-j**s,(e+1)**s) for j in range(e+1)]
  assert sum(probs)==1
  assert sum((e-j)*p for j,p in enumerate(probs))>=F(e,2**s)
  n+=1
for _ in range(260):
 ex=[r.randrange(1,8) for j in range(4)];v=[r.randrange(1,20) for j in ex];s=r.randrange(1,7)
 den=prod((e+1)**s for e in ex);om=sum(a*b for a,b in zip(ex,v))
 theta=F(r.randrange(1,5),5*2**s)
 mass=0;mu=0
 for js in product(*(range(e+1) for e in ex)):
  p=prod((j+1)**s-j**s for j in js)
  y=F(sum((e-j)*w for e,j,w in zip(ex,js,v)),om)
  if y>=theta:mass+=p
  mu+=p*y
 assert mu/den>=F(1,2**s)
 assert F(mass,den)>=(F(1,2**s)-theta)/(1-theta)
print('JENSEN_PRODUCT',n,260)
for s in (1,2,3):
 p=F(1,2**s);t=(p+1)/2
 tails=[]
 for k in (20,40,80):
  tails.append(sum(F(comb(k,j))*p**j*(1-p)**(k-j) for j in range(int(k*t)+(k*t!=int(k*t)),k+1)))
 assert tails[2]<tails[0]
print('SHARP_ABSTRACT_TAIL',3)
def bern(ps):
 a=[F(1)]
 for p in ps:
  b=[F(0)]*(len(a)+1)
  for i,q in enumerate(a):b[i]+=q*(1-p);b[i+1]+=q*p
  a=b
 return a
def cdf(a,k):return sum(a[:max(0,k+1)])
n=0
for _ in range(600):
 ps=[F(r.randrange(1,19),20) for _ in range(r.randrange(1,13))]
 qs=[F(r.randrange(1,19),20) for _ in range(r.randrange(1,9))]
 a,b=bern(ps),bern(qs)
 assert all(a[j]**2>=a[j-1]*a[j+1] for j in range(1,len(a)-1))
 ratios=[]
 for t in range(len(a)+len(b)+1):
  ratio=sum(p*cdf(a,t-v) for v,p in enumerate(b))/cdf(a,t)
  ratios.append(ratio)
 assert all(x<=y for x,y in zip(ratios,ratios[1:]))
 n+=len(ratios)
print('HETEROGENEOUS_CDF',600,n)
def dprob(ps,rows,caps):
 if any(x<0 for x in caps):return F(0)
 d={tuple([0]*len(rows)):F(1)}
 for p in ps:
  oo=defaultdict(F)
  for state,v in d.items():
   oo[state]+=v*(1-F(len(rows),p-1))
   for j in range(len(rows)):
    if state[j]<caps[j]:
     b=list(state);b[j]+=1;oo[tuple(b)]+=v/F(p-1)
  d=oo
 return sum(d.values())
n=0;pat=0
ps0=[29,31,37,41,43]
for _ in range(220):
 t=r.randrange(1,3);o=r.randrange(1,4)
 ps=[p for p in ps0 if r.random()<.8]
 caps=[r.randrange(0,4) for j in range(t+o)]
 pdel=dprob(ps,list(range(t+o)),caps)
 p0=dprob(ps0,list(range(t+o)),caps)
 restore=prod(1-F(t+o,p-1) for p in ps0 if p not in ps)
 assert pdel>=p0>=restore*pdel
 w0=dprob([p-t for p in ps],list(range(o)),caps[t:])
 extra=prod(1-F(t,p-1) for p in ps)
 qnew=w0*extra
 max_tags=sum(caps[:t])
 mass=F(0);largest=F(1)
 for z in product(range(t+1),repeat=len(ps)):
  if any(z.count(j+1)>caps[j] for j in range(t)):continue
  hit=[p for p,j in zip(ps,z) if j]
  prob=prod(F(1,p-1) if j else (1-F(t,p-1)) for p,j in zip(ps,z))
  w=dprob([p-t for p,j in zip(ps,z) if not j],list(range(o)),caps[t:])
  restore2=prod(1-F(o,p-1-t) for p in hit)
  assert w0<=w and w*restore2<=w0 and len(hit)<=max_tags
  if w0:largest=max(largest,w/w0)
  mass+=prob*w
  pat+=1
 assert mass==pdel
 assert qnew*largest>=pdel*extra
 n+=1
print('EXACT_DELETED_TARGET_REFERENCE',n,pat)
def tau(x):
 assert x>0
 ans=0
 for i in range(1,int(x**.5)+1):
  if x%i==0:ans += 1+(i*i!=x)
 return ans
F14={1,2,3,4,5,6,8,9,10,12,16,18,20,24}
assert F14=={h for h in range(1,257) if (h+2)<4*tau(h)}
Q=prod(p**7 for p in (2,3,5,7));H=30
n0=0;forced=0;repeats=0;heads=0;full=0
for _ in range(90):
 pset=r.sample([41,43,47,53,59,61,67,71],r.randrange(1,5))
 d=prod(pset);M=Q*d;b=r.randrange(d)
 while any(b%p in F14 for p in pset):b=r.randrange(d)
 a=Q*(b*pow(Q,-1,d)%d);Td={b%p for p in pset if p<=59 and 1<=b%p<=H}
 for h in range(1,H+1):
  g=gcd(M,a-h);g0=gcd(Q,h)
  assert g==g0*gcd(d,a-h) and gcd(M//g,(a-h)//g)==1
  assert all((h in Td) or (a-h)%p!=0 for p in pset if p<=59)
  for e in (1,2,3,5,7,9,41,43,47,53,59,61,67,71,121):
   roots=[t for t in range(e) if ((a-h)//g+(M//g)*t)%e==0]
   assert len(roots)==int(gcd(M//g,e)==1)
   n0+=1
  for p in pset:
   if (a-h)%p!=0:continue
   forced+=1
   assert g%p==0 and gcd(M//g,p)==1
   t0=(-(a-h)//g)*pow(M//g,-1,p)%p
   assert (a+M*t0-h)%(p*p)==0
   assert (a+M*((t0+1)%p)-h)%(p*p)!=0
   repeats+=1
 for f in F14:
  assert M%f==a%f==0
  vf=(a+M)//f-1
  assert vf%4==3 and all(vf%p for p in (2,3,5,7,*pset))
  heads+=1
print('ACTUAL_CRT',n0,forced,repeats,heads)
ps=(29,31,37,43);ds=[prod(p for j,p in enumerate(ps) if i>>j&1) for i in range(16)]
coeff={d:r.randrange(-4,5) for d in ds}
def lcm(a,b):return a*b//gcd(a,b)
coef=defaultdict(int)
for d,e in product(ds,repeat=2):coef[lcm(d,e)]+=coeff[d]*coeff[e]
norm=sum(F(abs(v)*14**sum(d%p==0 for p in ps),d) for d,v in coef.items())
invoice=sum(F(abs(coeff[d]*coeff[e])*14**sum(lcm(d,e)%p==0 for p in ps),lcm(d,e)) for d,e in product(ds,repeat=2))
assert norm<=invoice
for _ in range(1100):
 n=r.randrange(prod(ps));P=prod(p for p in ps if n%p in F14)
 lhs=sum(c for d,c in coeff.items() if P%d==0)**2
 rhs=sum(c for l,c in coef.items() if P%l==0)
 assert lhs==rhs
print('PHYSICAL_SIGNED_CRT',1100,'harmonic merge <= invoice',norm<=invoice)
print('ALL INDEPENDENT CONTROLS PASS')
