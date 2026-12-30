#!/usr/bin/env python3
"""Independent actual signed interval audit: enumerate bounded scalar predecessors
forward and pull back slope intervals, separately reconstruct positive references."""
from fractions import Fraction as F
from collections import defaultdict,Counter
from math import gcd,isqrt
from functools import lru_cache
import random,json,hashlib
RR=range(4,9);PS=[n for n in range(2,64) if all(n%d for d in range(2,isqrt(n)+1))]
LIM=100000
def raw(x,m,p=0,cap=None):
 g=gcd(x,m)
 if not p:return g
 assert g
 b=1
 while g%p==0:g//=p;b*=p
 return g*(min(b,cap) if cap else 1)
def step(R,m,x,p=0,cap=None):
 g=raw(x,m,p,cap);assert g>0
 return x+m+R if g==1 else x//g
def B(R,L):return 6*L+68+8*abs(R-L)
def scalar(R,p=0,cap=None):
 # Last negative mark (or left boundary) enumerated independently as
 # last origin; after it only the scalar ordinary reference.
 X=set(range(-B(R,64),B(R,64)+1))
 endings={-64:X}
 for j in range(-63,0):
  if p and cap is None:
   out={F(x,j).numerator for x in range(6*j+1,0) if 0<F(x,j)<6 and F(x,j).denominator%p}
   # Literal ratio x/j with integer x is exactly the allowed Q|j.
  else:out=set(range(1,-6*j))
  endings[j]=out
 definite=set()
 for j,S in endings.items():
  for m in range(j+1,0):S={step(R,m,x,p,cap) for x in S}
  definite|=S
 return sorted(definite)
# interval endpoints inclusive flags. Generic linear inequalities
# a*s <= b, strict if requested, not hand-selected cases per carry.
def constrain(I,a,b,strict=False):
 l,h,il,ih=I
 if a==0:return I if (b>0 or b==0 and not strict) else None
 v=F(b,a)
 if a>0:
  if v<h:h=v;ih=not strict
  elif v==h:ih=ih and not strict
 else:
  if v>l:l=v;il=not strict
  elif v==l:il=il and not strict
 return (l,h,il,ih) if l<h or l==h and il and ih else None
def legal(R,m,x,I):
 if abs(x)>B(R,1-m):return None
 for a,b,strict in [(-1,0,x<=0),(1,6,True),(m+R-5,6+x,False)]:
  I=constrain(I,a,b,strict)
  if I is None:return None
 return I
@lru_cache(None)
def predecessors(R,m,p):
 # Instead of iterating all divisors from a supplied y, enumerate
 # ALL legal precursor integers x in the proven physical bound.
 out=defaultdict(list);P=defaultdict(list)
 for x in range(-B(R,1-m),B(R,1-m)+1):
  g=raw(x,m,p)
  if g==1:out[x+m+R].append((x,1,-1))
  else:
   assert x%g==0
   out[x//g].append((x,g,0))
  if x<0:
   a=F(x,m)
   if a<6 and (not p or a.denominator%p):P[a.numerator].append((x,a))
 return out,P
def inv(R,x0,p=0,sig=None,N=128):
 I=(F(0),F(6),True,False) if sig is None else (sig,sig,True,True)
 I=legal(R,0,x0,I);S={(x0,I)} if I else set();counts=[]
 for m in range(-1,-N-1,-1):
  back,marks=predecessors(R,m,p);W=set()
  for y,(l,h,lc,hc) in S:
   for x,g,b in back.get(y,()):
    I=legal(R,m,x,(g*l+b,g*h+b,lc,hc))
    if I:W.add((x,I))
   if (l<0<h or l==0 and lc or h==0 and hc):
    for x,s in marks.get(y,()):
     I=legal(R,m,x,(s,s,True,True))
     if I:W.add((x,I))
  S=W;counts.append(len(S))
  if not S:break
 return S,counts
def seedset(R,Z,p=0,P=None):
 return sorted({step(R,0,x,p,P) for x in Z if x})
def contact(R,Z):
 scale=2**112;lo=0;hi=6*scale;X=1;prior=[];res=[];dmax=0
 for m in range(1,LIM+1):
  if m*lo<=scale*X<=m*hi:
   assert m<20
   # Directly invert exact contact slope using the preceding ACTUAL
   # positive full-gcd path, rather than G,V forward product.
   a=F(X,m)
   for g in reversed(prior):
    a=a-1 if g==1 else a*g
   if 0<=a<6:
    depths=[]
    for z in Z:
     if z<2:continue
     alive,C=inv(R,z,sig=z*a)
     assert not alive
     depths.append(len(C))
    res.append((m,X,str(a)));dmax=max(dmax,max(depths))
  g=raw(X,m);prior.append(g)
  X=step(R,m,X)
  if g==1:lo+=scale;hi+=scale
  else:lo=lo//g;hi=-(-hi//g)
 return res,dmax
origin=[]; contacts=[]
for R in RR:
 Z=scalar(R)
 assert min(Z)>0
 alive,c=inv(R,1); assert not alive
 origin.append((R,min(Z),max(Z),len(Z),len(c)))
 C,h=contact(R,Z);contacts.append((R,len(C),h,max(m for m,X,a in C)))
print("origin",origin)
print("contacts",contacts)
