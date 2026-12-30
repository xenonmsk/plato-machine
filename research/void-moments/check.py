from fractions import Fraction as F
from itertools import product,combinations
from math import comb, factorial, isqrt

def myprod(xs):
 r=F(1)
 for x in xs:r*=x
 return r
def es(b):
 a=[F(1)]
 for x in b:
  a=a+[F(0)]
  for i in range(len(a)-1,0,-1):a[i]+=x*a[i-1]
 return a
def fall(x,j):return myprod(x-i for i in range(j))
t=0
for m in range(1,7):
 for k in range(1,4):
  ps=[F((i+k)%5+1,8) for i in range(m)];bs=[p/(1-p) for p in ps]
  a=[F(max(0,min(4,k+2-j)),4) for j in range(m+2)]
  u0=es(bs); A=sum(a[j]**2*u0[j] for j in range(m+1))
  B=sum(ps[i]*sum((a[j]-a[j+1])**2*e for j,e in enumerate(es(bs[:i]+bs[i+1:]))) for i in range(m))
  xA=xB=0
  for x in product((0,1),repeat=m):
   u=[-1 if z else b for z,b in zip(x,bs)]
   K=sum(a[j]*v for j,v in enumerate(es(u)));w=myprod(p if z else 1-p for p,z in zip(ps,x))
   xA+=w*K*K;xB+=w*sum(x)*K*K;t+=1
  assert (A,B)==(xA,xB)
print("heterogeneous exact literal state identities",t)
for m,p in [(120,F(1,10)),(160,F(1,8)),(200,F(1,4)),(100,F(3,10)),(60,F(1,4))]:
 mu=m*p; r=isqrt((mu.numerator+mu.denominator-1)//mu.denominator)+1; L=(mu.numerator+mu.denominator-1)//mu.denominator+2*r; w=2*r
 a=[F(max(0,min(w,L+w-j)),w) for j in range(m+2)]
 b=p/(1-p);h=[comb(m,j)*b**j for j in range(m+1)]
 A=sum(a[j]**2*h[j] for j in range(m+1));B=m*p*sum((a[j]-a[j+1])**2*comb(m-1,j)*b**j for j in range(m))
 K=sum(a[j]*h[j] for j in range(m+1));e=(1-p)**(-m)
 assert A>=F(3,4)*e and B<=e/4 and (A-B)/K**2>=1/(2*e)
print("exact taper 5 parameter choices")
for mu in [F(1,3),F(2),F(11,2)]:
 for i,j in product(range(7),repeat=2):
  def c(x,k):return sum((-1)**v*comb(k,v)*fall(x,v)/mu**v for v in range(k+1))
  # E[(Z)_u(Z)_v] by shared-index counting
  z=sum((-1)**(u+v)*comb(i,u)*comb(j,v)*sum(comb(u,r)*comb(v,r)*factorial(r)*mu**(u+v-r) for r in range(min(u,v)+1))/mu**(u+v) for u in range(i+1) for v in range(j+1))
  assert z==(factorial(i)/mu**i if i==j else 0)
  if i: assert c(j+1,i)==c(j,i)-i*c(j,i-1)/mu
print("exact Charlier 147 orthogonality and shift pairs")
t=0
for m in range(3,12):
 for d in range(1,min(4,m)):
  k=2*d+1
  if k>=m:continue
  for roots in combinations(range(1,m+1),k):
   vals=[myprod(x-r for r in roots) for x in range(1,m+1)]
   if min(vals)<0<max(vals):continue
   R=set(roots);l=1 in R and (next((i for i in range(1,m+1) if i not in R))-1)%2==1;rr=m in R and (m-next(i for i in range(m,0,-1) if i not in R))%2==1
   if l:R.remove(1)
   if rr:R.remove(m)
   while R:
    a=min(R);assert a+1 in R;R.remove(a);R.remove(a+1)
   t+=1
print("finite integer cone adjacent roots",t)
t=0
for m in range(3,10):
 for p in [F(1,5),F(2,7)]:
  b=p/(1-p)
  def E(x,j):return sum(comb(m-x,j-u)*b**(j-u)*comb(x,u)*(-1)**u for u in range(j+1) if 0<=u<=x and 0<=j-u<=m-x)
  for i,j in product(range(min(m,4)+1),repeat=2):
   assert sum(comb(m,x)*p**x*(1-p)**(m-x)*E(x,i)*E(x,j) for x in range(m+1))==(comb(m,i)*b**i if i==j else 0);t+=1
  for x in range(m):
   for j in range(1,min(m,4)+1):assert E(x+1,j)+b*E(x+1,j-1)==E(x,j)-E(x,j-1)
print("exact Krawtchouk orthogonality and shifts",t)
for m,p,d in [(100000,F(1,100),904),(200000,F(1,100),1865),(400000,F(1,200),1865),(1000000,F(1,100),9700)]:
 mu=m*p;b=p/(1-p);R=F(d,1)/((m-d-1)*b);scale=10**10
 r=F(isqrt((R.numerator*scale**2)//R.denominator)+1,scale)
 assert r*r>=R and r<1
 lhs=(mu-p)*(1-r)**2;rhs=(1+b*r)**2*((1-p)+p*((1+r)/(1-b*r))**2)
 assert lhs>rhs
 print("directed finite near2mu positivity",m,p,d,2*d+1,f"ratio>={int(1000*lhs/rhs)}/1000")
for m,p,k,start in [(600,F(1,6),36,82),(1000,F(1,10),36,82),(2000,F(1,10),72,164)]:
 nodes=list(range(start,start+k+1));q0=(1-p)**m
 # removing atom 0 and adding its Lagrange interpolation on k+1 nodes matches ALL degree<=k
 w={x:myprod(F(-y,x-y) for y in nodes if y!=x) for x in nodes}
 assert all(comb(m,x)*p**x*(1-p)**(m-x)+q0*w[x]>=0 for x in nodes)
 for j in range(k+1):assert sum(w[x]*x**j for x in nodes)==(1 if j==0 else 0)
 print("exact finite positive-support Lagrange", m,p,k)
for T in range(60):
 J=sum((-1)**j*comb(T,j) for j in range(60) if j<=T);assert J==(T==0)
 for Z in range(80):assert J*(1-Z)<=int(T==Z==0)
print("aggregate Ω gate exact 4800 states")
# OR: conditional independent target per selected low-order subset
for orig in [F(1,4),F(1,3),F(1,2),F(2,3)]:
 u=F(1,5);e=(orig-u)/(1-u);assert u+(1-u)*e==orig
print("heterogeneous OR identity; ALL EXACT CONTROLS PASS")
