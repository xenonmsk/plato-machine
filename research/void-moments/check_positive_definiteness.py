from fractions import Fraction as F
from math import comb,isqrt,factorial
from functools import reduce
from operator import mul

def prod(s):return reduce(mul,s,F(1))
def ceilF(a):return -((-a.numerator)//a.denominator)
def sym(poly):return list(zip(*poly))
def pd(A):
 # Exact rational LDL/Schur positivity; not floating eigensolver.
 A=[list(map(F,row)) for row in A];n=len(A)
 for i in range(n):
  v=A[i][i]
  if v<=0:return False
  for j in range(i+1,n):
   for k in range(j,n):
    A[k][j]=A[j][k]=A[j][k]-A[j][i]*A[k][i]/v
 return True
def es(b):
 a=[F(1)]
 for x in b:
  a=[a[0]]+[a[j]+x*a[j-1] for j in range(1,len(a))]+[x*a[-1]]
 return a

# Nontrivial large heterogeneous exact directed taper without enumerating words:
# elementary symmetric polynomial via generating-factor convolution.
for ps in [[F(1,40),F(2,5),F(3,8),F(1,10)]*20,[F(2,3),F(1,3),F(7,8),F(1,20)]*25]:
 m=len(ps);mu=sum(ps,F(0));L=ceilF(mu)
 while (L-mu)**2<4*mu:L+=1
 w=1
 while w*w<4*mu:w+=1
 a=[F(1) if j<=L else max(F(0),F(L+w-j,w)) for j in range(m+2)]
 b=[p/(1-p) for p in ps];e=es(b);expM=prod(1/(1-p) for p in ps)
 A=sum(x*a[j]**2 for j,x in enumerate(e));K0=sum(x*a[j] for j,x in enumerate(e))
 B=F(0)
 # Exact polynomial division e(t)/(1+b_i t) by forward recurrence.
 for i,p in enumerate(ps):
  r=[e[0]]
  for j in range(1,m):r.append(e[j]-b[i]*r[-1])
  assert e[-1]==b[i]*r[-1] and sum(r)==expM/(1+b[i])
  B+=p*sum((a[j]-a[j+1])**2*r[j] for j in range(m))
 assert A>=F(3,4)*expM and B<=expM/4 and (A-B)*expM/K0**2>=F(1,2)
 print('large heterogeneous',m,'mu',mu,'L,w',L,w,'constant fraction ≥1/2 exact',flush=True)

# Raw Poisson moments by Touchard recurrence independent of Charlier transforms.
def poissonM(mu,n):
 a=[F(1)]
 for k in range(n):a.append(mu*sum(comb(k,j)*a[j] for j in range(k+1)))
 return a
# Binomial ordinary moments from exact falling factorial sequence and Stirling recurrence.
def binM(M,p,n):
 ff=[F(1)]
 for j in range(1,n+1):ff.append(ff[-1]*(M-j+1)*p)
 a=[F(1)];s=[1]
 for k in range(1,n+1):
  s=[0]+[j*(s[j] if j<len(s) else 0)+s[j-1] for j in range(1,k+1)]
  a.append(sum(s[j]*ff[j] for j in range(k+1)))
 return a
# E Z^i (Z-1)^j in monomial basis.
def rawmat(m,d):
 V=[[sum(comb(j,k)*(-1)**(j-k)*m[i+k] for k in range(j+1)) for j in range(d+2)] for i in range(d+2)]
 return V
def symmetric_form(V,d,f):
 R=[[f(V,i,j) for j in range(d+1)] for i in range(d+1)]
 return [[F(R[i][j]+R[j][i],2) for j in range(d+1)] for i in range(d+1)]
def plus(V,i,j):return V[i][j]
def left(V,i,j):return V[i][j+1]
# Monomial basis exact shifted product forms for near-Poisson threshold.
for mu,d in [(F(2),0),(F(5),1),(F(9),3),(F(25),15),(F(36),24),(F(49),35)]:
 assert F(d)<mu+1 and (mu+1-d)**2>4*mu and d<mu # d<(sqrt(mu)-1)^2
 V=rawmat(poissonM(mu,2*d+2),d)
 assert pd(symmetric_form(V,d,plus)) and pd(symmetric_form(V,d,left))
 print('Poisson exact shifted PD mu',mu,'d',d,'k',2*d+1,flush=True)

def directed_F(m,p,d):
 b=p/(1-p);r2=F(d)/((m-d-1)*b);scale=10**14
 r=F(isqrt((r2.numerator*scale**2)//r2.denominator)+1,scale)
 if r>=1:return False
 assert r*r>=r2
 lhs=(m*p-p)*(1-r)**2;rhs=(1+b*r)**2*((1-p)+p*((1+r)/(1-b*r))**2)
 return lhs>rhs
# Exact positivity for binomial finite endpoint forms in raw monomial basis at both M=m and m-1.
# Find largest passing d in moderate ranges, then test all required forms with no numerical eigensolver.
for m,p in [(120,F(1,10)),(400,F(1,20)),(350,F(1,10))]:
 ds=[d for d in range(1,min(int(m*p),30)) if 2*d+1<m and directed_F(m,p,d)]
 assert ds;d=max(ds);V=rawmat(binM(m,p,2*d+2),d);W=rawmat(binM(m-1,p,2*d+2),d)
 assert all(pd(symmetric_form(Z,d,form)) for Z in (V,W) for form in (plus,left))
 # Right and two-endpoint forms at m, same degree-space; actually stronger than needed.
 assert pd(symmetric_form(V,d,lambda A,i,j:m*A[i][j]-A[i+1][j]))
 assert pd(symmetric_form(V,d,lambda A,i,j:m*A[i][j+1]-A[i+1][j+1]))
 print('binomial exact all four PD m,p,d,k',m,p,d,2*d+1,flush=True)
for m,p,d in [(100000,F(1,100),904),(200000,F(1,100),1865),(400000,F(1,200),1865),(1000000,F(1,100),9700)]:
 assert directed_F(m,p,d)
print('directed asymptotic-scale guards4 pass')
print('all independent large taper and exact PD controls PASS')
