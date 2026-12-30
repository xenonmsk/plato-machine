from fractions import Fraction as F
from itertools import product
from math import comb, gcd, isqrt
# Exact integer-s weighted divisors; real-s extension is analytic Jensen in PROOF.
n=0
for e in range(1,31):
 for s in range(1,8):
  den=(e+1)**s
  assert sum(F(j**s,den) for j in range(1,e+1)) >= F(e,2**s)
  assert sum((j+1)**s-j**s for j in range(e+1))==den
  n+=1
print("exact single-prime Jensen controls",n)
n=0
for ex in product(range(1,5),repeat=3):
 for s in range(1,6):
  # Log-size weights abstract integral 1,2,4, yields exact omission values.
  total=1
  for e in ex: total*= (e+1)**s
  norm=sum(w*e for w,e in zip((1,2,4),ex))
  theta=F(1,2**(s+1))
  paid=0
  for a in product(*(range(e+1) for e in ex)):
   w=1
   for j in a: w*= (j+1)**s-j**s
   if sum(v*(e-j) for v,e,j in zip((1,2,4),ex,a))>=theta*norm:paid+=w
  assert F(paid,total)>=(F(1,2**s)-theta)/(1-theta)
  n+=1
print("exact product truncation controls",n)
# Exact parameter checks for fixed head bounds, no floating-point needed.
assert F(999,1000)*F(984,1000)*F(143,10)>14
assert F(18,10)*F(143,10)-15+F(6216,100)<73
assert F(984,118)>0 # stronger comparison immediately below
assert F(984,1000*118)>F(1,120)
assert 2**21*1000**10 < 4289**10 # 2^2.1 < 4.289
assert 2**21<10**10
assert 2**52*10000**25<42292**25
assert 2**52*59**25<250**25
assert F(999,1000)*F(765,1000)*F(184,10)>14
assert 82-74-F(18,10)*(F(184,10)-F(1403,100))>0
print("exact P73 .016 / P81 .235 constants")
# Each squarefree divisor CRT pair has one of three occupied choices per prime.
primes=(29,31,37,41)
C=3
tot=F(0)
for a,b in product(product((0,1), repeat=len(primes)),repeat=2):
 v=F(1)
 for p,x,y in zip(primes,a,b):
  if x or y: v*=F(14*C**(x+y),p)
 tot+=v
rhs=F(1)
for p in primes:rhs*=1+F(14*(2*C+C*C),p)
assert tot==rhs
print("exact signed harmonic pair multinomial",tot==rhs)
# Primitive CRT force after absorption: exact equivalence without co-prime assumption.
n=0
for M in range(1,25):
 for a in range(M):
  for h in range(1,17):
   g=gcd(M,a-h)
   assert gcd(M//g,(a-h)//g)==1
   for e in range(1,13):
    good=[k for k in range(e) if ((a-h)//g+(M//g)*k)%e==0]
    assert len(good)==(1 if gcd(M//g,e)==1 else 0)
    n+=1
print("exact absorbed AP primitive force",n)
for K in (14,20,73,81):
 for t in range(K-13):
  assert sum((-1)**j*comb(t,j) for j in range(K-13) if j<=t)==int(t==0)
print("exact Omega gate; ALL RECONSTRUCTED CONTROLS PASS")
