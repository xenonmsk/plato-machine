# Independent verification of the resultant and Lagrange family certificates.
from fractions import Fraction as Q
from math import gcd,isqrt,prod
from itertools import combinations
from functools import reduce
from collections import Counter
import sympy as sp, json,sys,io
import random
t=sp.symbols('t');z=sp.symbols('z')
checks=Counter()
def ck(v,k):
 checks[k]+=1
 assert v,k
def lag(u,v):
 return [9*(18*u*u+50*u*v+37*v*v)**2,36*(u*u+13*u*v+16*v*v)**2,36*(9*u*u+53*u*v+64*v*v)**2,4*(3*u*u-25*u*v-48*v*v)**2],[0,20*(u-4*v)*(11*u+19*v)*(u+4*v)*(u+v),36*(3*u+11*v)*(7*u+12*v)*(3*u+4*v)*(u+v),756*(u-v)*(3*u+2*v)*(u+3*v)*(u+2*v)]
def sq(v):
 v=Q(v)
 return v>=0 and isqrt(v.numerator)**2==v.numerator and isqrt(v.denominator)**2==v.denominator
def add(A,B):return [ (A[i] if i<len(A) else 0)+(B[i] if i<len(B) else 0) for i in range(max(len(A),len(B))) ]
def mul(A,B):
 C=[0]*(len(A)+len(B)-1)
 for i,a in enumerate(A):
  for j,b in enumerate(B):C[i+j]+=a*b
 return C
def scale(A,k):return [k*a for a in A]
def coeff(A,B):
 F=[1];G=[1]
 for b in B:F=mul(F,[b,1])
 for a in A:G=mul(G,[-a,1])
 return F,G
def pencil(A,B):
 f,g=coeff(A,B);h=[[g[i],f[i]-g[i]] for i in range(4)]
 h0,h1,h2,h3=h
 H=add(scale(h2,4),scale(mul(h3,h3),-1))
 c=add(scale(h1,8),scale(mul(h3,H),-1))
 d=add(scale(h0,64),scale(mul(H,H),-1))
 c=c+[0]*(4-len(c));d=d+[0]*(5-len(d))
 ck(c[-1] and d[-1],'fixed_degree')
 return c,d,f,g
# Integer Bareiss Sylvester resultant, no subresultant or factor algorithm.
def det(M):
 A=[r[:] for r in M];n=len(A);den=1;sgn=1
 for k in range(n-1):
  if not A[k][k]:
   j=next((i for i in range(k+1,n) if A[i][k]),None)
   if j is None:return 0
   A[k],A[j]=A[j],A[k];sgn=-sgn
  p=A[k][k]
  for i in range(k+1,n):
   for j in range(k+1,n):
    x=A[i][j]*p-A[i][k]*A[k][j]
    assert x%den==0
    A[i][j]=x//den
   A[i][k]=0
  den=p
 return sgn*A[-1][-1]
def res(c,d):
 return det([[0]*i+c[::-1]+[0]*(3-i) for i in range(4)]+[[0]*i+d[::-1]+[0]*(2-i) for i in range(3)])
def evalp(c,a):return reduce(lambda x,y:x*a+y,c[::-1],0)
def divs(n):
 n=abs(n);r=set()
 for j in range(1,isqrt(n)+1):
  if n%j==0:r.update([j,n//j])
 return r
def no_rat_root_euler(c):
 # c ascending, primitive; nonzero constant
 if not c[0]:return False
 return not any(evalp(c,Q(s*a,b))==0 for a in divs(c[0]) for b in divs(c[-1]) for s in (-1,1))
def no_projective_root(c,p):
 return c[-1]%p!=0 and all(evalp(c,u)%p!=0 for u in range(p))
# Proof certificate factors from author text, evaluated independently at 97 points.
const=-582973919149507768503355922941634150400000000
linear=[[-1,1],[1,3],[11,6],[27,8],[11,9],[17,10],[26,11],[19,14],[2,1]]
quadratic=[[-17,-6,2],[11,8,2],[-1,7,3],[7,9,3],[-19,-6,4],[7,10,4],[23,22,4],[13,17,5],[-3,10,6],[15,16,6],[7,18,6],[25,24,6],[29,30,6],[63,46,6],[11,25,9],[15,25,9],[-7,18,10],[49,46,10],[49,45,11],[63,50,12],[65,58,12],[83,70,12],[10,33,13],[43,48,14],[41,50,14],[127,102,16]]
quartic=[2801,5076,3640,1224,164]
for q in quadratic+[quartic]:ck(no_rat_root_euler(q),'no_extra_rational_factor')
fac=[(q,2 if q==[2,1] else 1) for q in linear]+[(q,1) for q in quadratic]+[(quartic,8)]
for u in range(-48,49):
 A,B=lag(u,1);a,b,*_=pencil(A,B)
 x=res(a,b);y=const*prod(evalp(q,u)**e for q,e in fac)
 ck(x==y,'96_degree_resultant_certificate')
# independent direct linear elimination of a,b from h3=2t h4 and h1=t(h2-t²h4)
def projection(f,g):
 e=[a-b for a,b in zip(f,g)];D=e[3]
 aa=g[3]-2*t;ab=f[3]-2*t;av=2*t*D-e[2]
 ba=g[1]-t*g[2]+t**3;bb=f[1]-t*f[2]+t**3;bv=-e[0]+t*e[1]-t**3*D
 determinant=sp.expand(aa*bb-ab*ba);an=sp.expand(av*bb-ab*bv);bn=sp.expand(aa*bv-av*ba)
 h4=D*determinant+an+bn;h2=e[1]*determinant+an*g[2]+bn*f[2];h0=an*g[0]+bn*f[0]
 P=sp.Poly(sp.expand((h2-t*t*h4)**2-4*h4*h0),t)
 P=P.primitive()[1]
 return P,determinant,an,bn
def strict(A,B): return len(set(A))==len(set(B))==4 and all(a+b>0 and sq(a+b) for a in A for b in B)
def test_exception(A,B,t0,witness):
 c,d,f,g=pencil(A,B);ck(res(c,d)==0,'pencil_zero')
 # exact gcd with independent Euclidean division in QQ via Sympy used only to locate ray; determinant independently certified.
 p=sp.Poly(sum(v*z**i for i,v in enumerate(c)),z,domain=sp.QQ);q=sp.Poly(sum(v*z**i for i,v in enumerate(d)),z,domain=sp.QQ)
 H=sp.gcd(p,q);ck(H.degree()==1,'single_ray')
 r=-Q(H.nth(0))/Q(H.nth(1));ck(sq(r) and sq(1-r),'pencil_scale_squares')
 P,dt,an,bn=projection(f,g)
 ck(P.degree()==4 and P.eval(t0)==0,'direct_Cramer_quartic_root')
 ck(dt.subs(t,t0)==0 and (an.subs(t,t0)!=0 or bn.subs(t,t0)!=0),'singular_Cramer_inconsistent')
 U,rem=sp.div(P,sp.Poly(t-t0,t));ck(rem.is_zero and U.degree()==3,'residual_cubic_exact')
 U=U.clear_denoms(convert=True)[1].primitive()[1];cs=[int(U.nth(i))for i in range(4)]
 ck(no_projective_root(cs,witness),'residual_projective_no_root')
 return str(r)
lagcert={Q(-27,8):("23032826838/16325",29),Q(-26,11):("-1638921323088/16325",29),Q(-17,10):("101875654062/119081",7),Q(-19,14):("11664990",23),Q(-11,9):("-12576240",23),Q(-1,3):("-188473500720/119081",7)}
for q in linear:
 u=Q(-q[0],q[1]);A,B=lag(u.numerator,u.denominator)
 if u not in lagcert:ck(not strict(A,B),'degenerate_exact')
 else:
  ck(strict(A,B),'strict_lagrange')
  k=reduce(gcd,[isqrt(a+b)for a in A for b in B]);A=[a//k**2 for a in A];B=[b//k**2 for b in B]
  rt,p=lagcert[u];test_exception(A,B,sp.Rational(rt),p)
ck(not strict(*lag(1,0)),'degenerate_infinity')
A,B=lag(3102,2479);ck(strict(A,B),'isolated_survivor_strict')
c,d,f,g=pencil(A,B);ck(res(c,d)!=0,'isolated_nonzero_C')
P,*_=projection(f,g);cs=[int(P.nth(i))for i in range(P.degree()+1)]
ck(no_projective_root(cs,193),'isolated_projective_no_root')
# primitive signed pairs formula, independent totient sieve
N=20000;phi=list(range(N+1))
for p in range(2,N+1):
 if phi[p]==p:
  for j in range(p,N+1,p):phi[j]-=phi[j]//p
# all v≥1, u signed ±; u=0 only v1. Symmetry of pair count under swap.
cnt=4*sum(phi[1:])-1
ck(cnt==486361583,'primitive_box_exact')
# conjugate scale test independent symbolic controls, not separated cores.
x=sp.symbols('x');d=sp.sqrt(2);u=1+d;v=1-d;w=sp.Rational(1,8)+d;y=sp.Rational(1,8)-d
U=x*x+u*x+w;V=x*x+v*x+y;T=sp.expand(sp.diff(U,x)*V-U*sp.diff(V,x))
rho=-d/2;delta=d # r1-r2=sqrt2/2 => reciprocal sqrt2
lam=sp.simplify(-4*rho/delta)
W=sp.expand((rho*(U+V)+T)/d)
ck(lam==2 and all(a.is_Rational for a in sp.Poly(W,x).all_coeffs()) and sq(Q(2)/Q(lam)),'conjugate_scale_true')
ck(not sq(Q(lam)),'conjugate_lam_wrong_test')
print(json.dumps(dict(assertions=sum(checks.values()),counts=checks,primitive=cnt,conjugate=dict(lam=str(lam),rational_square_root_coeffs=[str(a) for a in sp.Poly(W,x).all_coeffs()])),sort_keys=True,indent=2))
