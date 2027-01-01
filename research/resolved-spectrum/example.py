"""Finite coefficient checks for the selected hierarchical family.
The tests are exact in a truncated Laurent algebra; no orbit is integrated.
They are illustrations, not a proof of the asymptotic theorem.
"""
if not __debug__:
    raise RuntimeError("Enable Python assertions")
from fractions import Fraction as F
from math import comb
# Dictionary Laurent series in exp(i theta) with real coefficients. Indices (z-degree,mode).
N=19
def add(*terms):
 out={}
 for t in terms:
  for k,v in t.items():out[k]=out.get(k,0)+v
 return {k:v for k,v in out.items() if v}
def scale(A,r=1,d=0,j=0):
 return {(a+d,b+j):r*c for (a,b),c in A.items() if a+d<=N and r*c}
def mul(A,B):
 out={}
 for (i,n),u in A.items():
  for (j,m),v in B.items():
   k=(i+j,n+m)
   if i+j<=N:out[k]=out.get(k,0)+u*v
 return {k:v for k,v in out.items() if v}
def square(A):return mul(A,{(i,-j):v for (i,j),v in A.items()})
one={(0,0):F(1)}
def powseries(A,t):
 q=add(A,scale(one,-1))
 assert all(i>0 for i,j in q)
 total=one;term=one
 for j in range(1,N+1):
  term=scale(mul(term,q),(t-j+1)/j)
  if not term:break
  total=add(total,term)
 return total
def mean(A):return {k:v for k,v in A.items() if k[1]==0}
def velocity(A,inner):
 return add({(i,j):v*(j+int(inner)) for (i,j),v in A.items()},
   scale({(i,j):v*(int(not inner)-j) for (i,j),v in A.items()},1,3))
def model(a,b,f,perturb):
 M=a+b
 H=M/f**3
 c=H-M
 alpha=c/H
 eta=c*M*f/(a*b)
 delta=F(a-b,M)
 C=F(15,16)*alpha*f*delta
 ell={(0,1):F(-1,2),(0,-1):F(3,2)}
 V0={(0,0):F(-1,6),(0,2):F(3,16),(0,-2):F(-19,16)}
 X=add(one,scale(ell,C,5),scale(V0,alpha,6))
 Y=add(one,scale(one,alpha/(4*eta),4))
 if perturb:
  X=add(X,scale(ell,F(2,7),7),{(8,3):F(4,5),(8,-2):F(5,6),(8,0):F(-3,2),(9,0):F(3,4)})
  Y=add(Y,{(10,2):F(-8,3),(10,-2):F(3,4),(8,0):F(7,8),(9,0):F(-5,7)})
 def inv(Z):return powseries(square(Z),F(-1,2))
 V=add(inv(X),scale(inv(add(Y,scale(X,f*b/M,2,1))),c*f/b,2),
           scale(inv(add(Y,scale(X,-f*a/M,2,1))),c*f/a,2))
 K=add(scale(square(velocity(X,True)),F(1,2)),
       scale(square(velocity(Y,False)),eta/2,-4))
 L=mean(add(V,K));B=scale(L,F(2,3))
 G=powseries(B,F(3,2))
 A=add(mul(B,powseries(V,F(-1))),scale(one,-1))
 assert {i:v for (i,j),v in B.items() if i<10}=={0:F(1),2:eta,6:alpha/6}
 for i in range(1,16,2):
  assert L.get((i,0),0)=={13:C*C/2,15:-F(97,32)*alpha**2}.get(i,0)
  assert G.get((i,0),0)=={13:C*C/2,15:eta*C*C/4-F(97,32)*alpha**2}.get(i,0)
 assert {k:v for k,v in A.items() if k[0]<=6}==add({(5,j):C/2 for j in [-1,1]}, {(6,j):-F(7,8)*alpha for j in (-2,2)})
 return (a,b,c,C,L.get((13,0),0),L.get((15,0),0))
for mass in [(1,1,F(1,2)),(1,2,F(2,3)),(2,1,F(2,3)),(10,3,F(5,7)),(1,100,F(1,11)),(3,3,F(10,11))]:
 print('verified',model(*mass,False));model(*mass,True)

# Equal unit masses. K_c=pi/2, f=(2/3)^(1/3).
# The two width coefficients are sqrt(12/7) and (2/3)^(1/4).
assert F(12,7)**2>F(2,3)
# Machin's identity and alternating remainders.
def atan(k):
    a=sum(F((-1)**n,(2*n+1)*k**(2*n+1)) for n in range(24))
    return a,a+F(1,49*k**49)
a,b=atan(5)
c,d=atan(239)
lower_pi,upper_pi=16*a-4*d,16*b-4*c
assert 3<lower_pi<upper_pi<F(22,7)
def numerator(t):
    # floor(10^15 (2/3)^(1/4)) by bisection
    l,h=0,t
    while h-l>1:
        v=(l+h)//2
        if 3*v**4>2*t**4:
            h=v
        else:
            l=v
    assert 3*l**4<=2*t**4<3*h**4
    return l
t=10**15
v=numerator(t)
from math import floor,ceil
q=10**12
lo=floor(F(24*q*v,t)/upper_pi**4)
hi=ceil(F(24*q*(v+1),t)/lower_pi**4)
assert hi-lo==1
print('Unit-mass leading coefficient is strictly between',F(lo,q),'and',F(hi,q))
print('Decimal enclosure:', f'{lo//q}.{lo%q:012d}',f'{hi//q}.{hi%q:012d}')
# Degree threshold in the off-line estimate.
assert 9<21 and 81<4*21
