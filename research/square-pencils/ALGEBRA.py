#!/usr/bin/env python3
# Exact C3059 controls. Python 3 + sympy; no floating point.
import sympy as s,math,itertools,json,collections,sys
from fractions import Fraction as Q
from functools import reduce
from sympy.polys.rings import ring
from sympy import ZZ
x,r,t=s.symbols('x r t')
def lag(u,v):
 return [9*(18*u*u+50*u*v+37*v*v)**2,36*(u*u+13*u*v+16*v*v)**2,36*(9*u*u+53*u*v+64*v*v)**2,4*(3*u*u-25*u*v-48*v*v)**2],[0,20*(u-4*v)*(11*u+19*v)*(u+4*v)*(u+v),36*(3*u+11*v)*(7*u+12*v)*(3*u+4*v)*(u+v),756*(u-v)*(3*u+2*v)*(u+3*v)*(u+2*v)]
def sq(z):
 z=Q(z);return z>=0 and math.isqrt(z.numerator)**2==z.numerator and math.isqrt(z.denominator)**2==z.denominator
def prod(vals):
 f=[1]
 for v in vals:
  z=[0]*(len(f)+1)
  for i,a in enumerate(f):z[i]+=v*a;z[i+1]+=a
  f=z
 return f
def pencil(A,B):
 f=prod(B);g=prod([-a for a in A]);e=[a-b for a,b in zip(f,g)]
 h=[g[i]+r*e[i]for i in range(4)]
 p=s.Poly(8*h[1]-h[3]*(4*h[2]-h[3]**2),r)
 q=s.Poly(64*h[0]-(4*h[2]-h[3]**2)**2,r)
 return s.gcd(p,q).primitive()[1],f,g
def projection(f,g):
 e=[a-b for a,b in zip(f,g)];D=e[3]
 C=[D*((e[i-1]if i else 0)-D*g[i])+e[i]*(D*g[3]-e[2])for i in range(3)];u=[D*g[i]-g[3]*e[i]for i in range(3)];v=[2*e[i]for i in range(3)]
 U=u[2]+v[2]*t-D*t*t;V=C[2]*t-C[1];Z=u[1]+v[1]*t-t*U;L=C[2]*(u[1]+v[1]*t)-C[1]*U
 q=s.Poly(L*L-4*D*V*(C[0]*Z+(u[0]+v[0]*t)*V),t).primitive()[1]
 return q,V,Z
def no_root_mod_prime(q):
 assert q.degree()>=1
 c=list(map(int,q.all_coeffs()))
 for p in s.primerange(2,10000):
  if c[0]%p==0:continue
  if all(sum((a%p)*pow(z,len(c)-1-i,p)for i,a in enumerate(c))%p!=0 for z in range(p)):return int(p)
 return None
def verify_exception(A,B):
 assert len(set(A))==len(set(B))==4 and all(a+b>0 and sq(a+b)for a in A for b in B)
 g,f,h=pencil(A,B)
 assert g.degree()==1
 z=next(iter(g.ground_roots()));assert sq(z) and sq(1-z)
 P,V,Z=projection(f,h)
 roots=P.ground_roots();assert len(roots)==1
 tt=next(iter(roots));assert Z.subs(t,tt)==0 and V.subs(t,tt)!=0
 factors=s.factor_list(P)[1];nonlinear=[q for q,e in factors if q.degree()>1];assert sum(q.degree()for q in nonlinear)==3
 witnesses=[no_root_mod_prime(q) for q in nonlinear]
 assert all(witnesses)
 return [str(z),str(tt),witnesses]
# Universal symbolic coefficients.
u,v,w=s.symbols('u v w');h0=w*w;h1=2*v*w;h2=v*v+2*u*w;h3=2*u*v;h4=u*u
assert s.expand(8*h1*h4*h4-h3*(4*h2*h4-h3*h3))==0
assert s.expand(64*h0*h4**3-(4*h2*h4-h3*h3)**2)==0
u,v,w,y,rho=s.symbols('u v w y rho')
U=x*x+u*x+w;V=x*x+v*x+y;T=s.diff(U,x)*V-U*s.diff(V,x)
du=u*u-4*w;dv=v*v-4*y;M=4*(w+y)-2*u*v;Delta=(u+v)**2-8*(w+y)
assert s.expand(T*T-dv*U*U-M*U*V-du*V*V)==0
assert s.expand(2*x*(U-V)-(u*V-v*U-T))==0
assert s.expand(du+dv-M-Delta)==0
K=2*rho*rho+2*(u-v)*rho+M
W=rho*(U+V)+T
expr=W*W+4*rho*x*(U*U-V*V)-((rho-v)**2-4*y)*U*U-((rho+u)**2-4*w)*V*V
assert s.expand(expr-K*U*V)==0
print('universal square, Wronskian, two-pencil symbolic identities OK')
# Real separated synthetic controls; no claim their physical cells are squares.
U=x*(x+s.Rational(23,2));V=(x-1)*(x-2)
F=s.expand((U*U-s.Rational(1,16)*V*V)/s.Rational(15,16))
G=s.expand((V*V-s.Rational(1,10**6)*U*U)/(1-s.Rational(1,10**6)))
# Each of F,G factors into two quadratics with real roots in disjoint regions.
for j,q in [('F+',U+V/4),('F-',U-V/4),('G+',V+U/1000),('G-',V-U/1000)]:
 q=s.Poly(q,x);lo,hi=(s.Rational(-30),s.Rational(1,2)) if j[0]=='F' else (s.Rational(1,2),s.Rational(5,2))
 assert q.count_roots(lo,hi)==2
f=[s.Poly(F,x).nth(i)for i in range(5)];g=[s.Poly(G,x).nth(i)for i in range(5)]
# Direct conic pencil gcd on synthetic separated data.
h=[g[i]+r*(f[i]-g[i])for i in range(4)]
p=s.Poly(8*h[1]-h[3]*(4*h[2]-h[3]**2),r);q=s.Poly(64*h[0]-(4*h[2]-h[3]**2)**2,r)
assert s.gcd(p,q).degree()==2
delta=s.cancel((F-G)/(U*U-V*V));assert not delta.has(x)
T=s.diff(U,x)*V-U*s.diff(V,x)
for rho in (-s.Rational(7,2),-s.Integer(11)):
 lam=-4*rho/delta;W=rho*(U+V)+T;rest=s.expand(W*W/lam-x*(F-G));a,b=s.symbols('a b')
 sol=s.solve(s.Poly(rest-a*G-b*F,x).all_coeffs(),(a,b));assert len(sol)==2
 assert s.expand(rest-sol[a]*G-sol[b]*F)==0 and s.cancel(sol[a]+sol[b])==s.Rational(225,4)/lam
 print('synthetic two-pencil positive Delta',str(rho),'scale',str(lam),'scale square',sq(lam))
# Opposite symmetric reciprocal core: actual rational strict labels, but not a square grid.
A=[Q(2),Q(1,2),Q(40,9),Q(9,40)];B=A
g,_,_=pencil(A,B);assert g.degree()==2 and len(g.ground_roots())==2
print('synthetic two-pencil negative Delta, all real finite candidates excluded')
# Homogeneous Lagrange family exact square-pencil resultant factorization.
R,rr,z,xx=ring('r,z,x',ZZ)
A,B=lag(z,1)
F=reduce(lambda a,b:a*b,[xx+b for b in B]);G=reduce(lambda a,b:a*b,[xx-a for a in A])
f=[R.from_dict({(i,k,0):v for (i,k,l),v in F.items()if l==j})for j in range(4)]
g=[R.from_dict({(i,k,0):v for (i,k,l),v in G.items()if l==j})for j in range(4)]
h=[g[i]+rr*(f[i]-g[i])for i in range(4)]
P3=8*h[1]-h[3]*(4*h[2]-h[3]**2);P4=64*h[0]-(4*h[2]-h[3]**2)**2
res=P3.resultant(P4);fac=res.factor_list();assert res.degree()==94
print('Lagrange weighted resultant degree 96, affine94, infinity mult2; factors:')
print(fac[0])
for f,e in fac[1]:print(f.degree(),e,str(f))
roots=[]
for f,e in fac[1]:
 p=s.Poly(f.as_expr());roots.extend(Q(z)for z in p.ground_roots())
assert sorted(roots)==sorted([Q(1),Q(-1,3),Q(-11,6),Q(-27,8),Q(-11,9),Q(-17,10),Q(-26,11),Q(-19,14),Q(-2)])
for z in sorted(roots)+[None]:
 A,B=lag(z.numerator,z.denominator)if z is not None else lag(1,0)
 if len(set(A))!=4 or len(set(B))!=4 or not all(a+b>0 and sq(a+b)for a in A for b in B):
  print('degenerate',z);continue
 d=reduce(math.gcd,[math.isqrt(a+b)for a in A for b in B]);A=[a//(d*d)for a in A];B=[b//(d*d)for b in B]
 print('Lagrange exceptional',z,verify_exception(A,B))
A,B=lag(3102,2479);assert len(set(A))==len(set(B))==4 and all(a+b>0 and sq(a+b)for a in A for b in B)
g,f,h=pencil(A,B);P,V,Z=projection(f,h);assert g.degree()==0 and not P.ground_roots()
print('extra finite-sieve survivor exact strict core',A,B,'no projected Q root; modular no-root prime',no_root_mod_prime(P))
