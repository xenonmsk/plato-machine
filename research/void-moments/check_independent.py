from fractions import Fraction as F
from itertools import combinations as C, product
from math import comb,isqrt, factorial
from functools import reduce
from operator import mul

def prod(s):return reduce(mul,s,F(1))
def es(z,j):return sum((prod(q) for q in C(z,j)),F(0))
def ceilF(a):return -((-a.numerator)//a.denominator)
def taper(p):
 mu=sum(p,F(0));L=ceilF(mu)
 while (L-mu)**2<4*mu:L+=1
 w=1
 while w*w<4*mu:w+=1
 return L,w,[F(1) if j<=L else max(F(0),F(L+w-j,w)) for j in range(len(p)+2)]
# Independent hetero literal enumerations incl p>1/2 and sparse mixed tiny parameters.
states=0
for ps in [[F(1,100),F(2,3)],[F(9,10),F(1,2),F(1,7)],[F(1,17),F(3,5),F(9,11),F(1,100),F(4,5)],[F(3,4)]*8,[F(1,20)]*7]:
 m=len(ps);b=[p/(1-p) for p in ps];L,w,a=taper(ps)
 e=[es(b,j) for j in range(m+1)];Mexp=prod(1/(1-p) for p in ps)
 A=sum(a[j]**2*e[j] for j in range(m+1))
 B=sum(ps[i]*sum((a[j]-a[j+1])**2*es(b[:i]+b[i+1:],j) for j in range(m)) for i in range(m))
 K0=sum(a[j]*e[j] for j in range(m+1))
 actualA=actualB=0
 for x in product((0,1),repeat=m):
  U=[-1 if z else b[i] for i,z in enumerate(x)]
  # Compute polynomial by literally summing all monomials, not recurrence.
  K=sum(a[j]*es(U,j) for j in range(m+1));Z=sum(x)
  wt=prod(ps[i] if z else 1-ps[i] for i,z in enumerate(x))
  actualA+=wt*K*K;actualB+=wt*Z*K*K
  assert (1-Z)*(K/K0)**2 <= int(Z==0)
  for t in (0,1,7,59):
   J=sum((-1)**j*comb(t,j) for j in range(t+1))
   assert J*(1-Z)*(K/K0)**2<=int(t==Z==0)
  states+=1
 assert (A,B)==(actualA,actualB)
 assert A>=F(3,4)*Mexp and B<=F(1,4)*Mexp and (A-B)/K0**2>=1/(2*Mexp)
 print('heterogeneous exact',m,'L,w',L,w,'constant void fraction',round(float((A-B)*Mexp/K0**2),6))
print('heterogeneous exact literal states',states,flush=True)
# Actual source heads: select a few protected centered integers (not the asymptotic arithmetic population, no root search).
def factor(n):
 a={};p=2
 while p*p<=n:
  if n%p==0:
   a[p]=0
   while n%p==0:n//=p;a[p]+=1
  p=3 if p==2 else p+2
 if n>1:a[n]=1
 return a
def tau(n):return prod(e+1 for e in factor(n).values())
F14=(1,2,3,4,5,6,8,9,10,12,16,18,20,24)
assert all(2<=F(f+2,tau(f))<4 for f in F14)
N=4*720**2;checks=0
for t in range(1,13):
 n=N*t;T=0;ok=True
 for f in F14:
  v=n//f-1;fac=factor(v);T+=sum(fac.values())-1;prime=sum(fac.values())==1
  assert n%f==0 and v%4==3 and tau(n-f)==tau(f)*tau(v)
  assert (tau(n-f)<=f+2)==prime
  ok &= prime;checks+=1
 assert (T==0)==ok
 if T<=59:
  J=sum((-1)**j*comb(T,j) for j in range(T+1));assert J==ok
print('actual protected-head checks',checks,'not an actual critical cohort',flush=True)

# Exact finite-cone extreme root classification for all degrees, including even, endpoints.
cone=0;oddends=0
for m in range(2,13):
 for k in range(1,m):
  for roots in C(range(1,m+1),k):
   vals=[prod(x-r for r in roots) for x in range(1,m+1)]
   if min(vals)<0<max(vals):continue
   R=set(roots);first=next(i for i in range(1,m+1) if i not in R);last=next(i for i in range(m,0,-1) if i not in R)
   left=(first-1)%2;right=(m-last)%2
   if left:R.remove(1)
   if right:R.remove(m)
   if k%2:assert left+right==1;oddends+=1
   pairroots=[]
   while R:
    a=min(R);assert a+1 in R;R.remove(a);R.remove(a+1);pairroots.append(a)
   fv=[(x-1 if left else 1)*(m-x if right else 1)*prod((x-a)*(x-a-1) for a in pairroots) for x in range(1,m+1)]
   j=first-1;scale=vals[j]/fv[j];assert all(vals[i]==scale*fv[i] for i in range(m)) and all(v>=0 for v in fv)
   cone+=1
print('finite extreme cones all degrees',cone,'odd single endpoint',oddends,flush=True)

# Construct nonzero finite exchangeable law with exact k-wise bits via independent rational Lagrange search.
m=12;p=F(2,5);k=3;q=[comb(m,x)*p**x*(1-p)**(m-x) for x in range(m+1)]
Y=None
for nodes in C(range(1,m+1),k+1):
 w={x:prod(F(-y,x-y) for y in nodes if y!=x) for x in nodes}
 if any(q[x]+q[0]*w[x]<0 for x in nodes):continue
 Y=q[:];Y[0]=0
 for x in nodes:Y[x]+=q[0]*w[x]
 assert all(y>=0 for y in Y)
 assert all(sum(Y[x]*x**j for x in range(m+1))==sum(q[x]*x**j for x in range(m+1)) for j in range(k+1))
 break
assert Y is not None
# Actual finite subset law: sum over all possible 2^m sets for every prescribed pattern via exchangeability.
# For q positive bits, t negatives, P(pattern|Y=y)=C(m-q-t,y-q)/C(m,y).
def pat(q,t):
 return sum(Y[y]*F(comb(m-q-t,y-q),comb(m,y)) for y in range(m+1) if q<=y<=m-t)
for l in range(k+1):
 for a in range(l+1):assert pat(a,l-a)==p**a*(1-p)**(l-a)
# OR independent extra bits, heterogeneous targets varied (can exceed 1/2).
target=[F(2,5),F(1,2),F(3,4),F(4,5)]*3;extra=[(v-p)/(1-p) for v in target]
joint=0
for l in range(1,k+1):
 for ids in C(range(m),l):
  for y in product((0,1),repeat=l):
   P=0
   for x in product((0,1),repeat=l):
    pr=pat(sum(x),l-sum(x))
    for j,i in enumerate(ids):
     if x[j]==1:pr*=y[j]
     else:pr*=extra[i] if y[j] else 1-extra[i]
    P+=pr
   assert P==prod(target[i] if y[j] else 1-target[i] for j,i in enumerate(ids));joint+=1
assert Y[0]==0
print('literal positive Y on1..12 matching Bin(12,2/5) through3',nodes,'OR all specific patterns',joint,flush=True)
print('all independent taper, head, cone, finite pattern tests PASS')
