#!/usr/bin/env python3
"""Independent actual prefix and rational-interval certificates for the intermediate parameter range."""
from math import gcd,lcm
from fractions import Fraction
from hashlib import sha256
from random import Random
from collections import Counter
import json
# Alternative Euclidean endpoint recursion, reversal of strictness on inversion.
# Because base integer is coordinatewise minimal numerator and denominator,
# subtracting a common nonnegative integer and inverting preserves that property.
def simplest(ln,ld,lc,un,ud,uc):
    todo=[]
    while True:
        k,rem=divmod(ln,ld)
        j=k if rem==0 and lc else k+1
        if ud==0 or j*ud<un or j*ud==un and uc:
            a,b=j,1;break
        assert un-k*ud>0
        todo.append(k)
        ln,ld,lc,un,ud,uc=ud,un-k*ud,uc,ld,rem,lc
    while todo:
        k=todo.pop();a,b=k*a+b,a
    assert b>0 and gcd(a,b)==1
    return a,b
def brute(L,U,lc,uc):
    for j in range(1,10000):
        a,b=divmod(L.numerator*j,L.denominator)
        if b or not lc:a+=1
        if a*U.denominator<U.numerator*j or uc and a*U.denominator==U.numerator*j:
            return a,j
    raise AssertionError('small brute cap')
rng=Random(5656)
a=0
for i in range(15000):
    L=Fraction(rng.randrange(0,200),rng.randrange(1,52))
    U=L+Fraction(rng.randrange(1,11),rng.randrange(1,211))
    lc=bool(rng.randrange(2));uc=bool(rng.randrange(2))
    t=simplest(L.numerator,L.denominator,lc,U.numerator,U.denominator,uc)
    z=brute(L,U,lc,uc)
    assert t==z,(L,U,lc,uc,t,z)
    a+=1
print("independent open/closed rational brute",a)
# Actual scalar clock from x(1)=1, use standard-library integer gcd.
# Independent check prefix slope expression; verify alternative state recursion.
M=4096
rows=[];best=None;tests=0;monotone=0;binary=0
for R in range(9,1001):
    X,G,V=1,1,0
    prev=0
    for m in range(1,M+1):
        S=G*X-m*V
        assert not 0<2*(R-6)*S<=3*m
        tests+=1
        if m in (1,2,4,8,16,32,64,128,256,512,1024,2048,4096):
            num,den=simplest(V,G,False,2*(R-6)*V+3,2*(R-6)*G,True)
            assert G*num-m*0-den*V>0
            assert 2*(R-6)*(G*num-den*V)<=3*den
            assert den>=prev;prev=den;monotone+=1
        if m==M:break
        raw=gcd(m,X)
        if raw==1:
            V+=G;X+=R+m
        else:
            assert X%raw==0
            X//=raw;G*=raw
    assert den>M
    if best is None or den<best[0]:best=(den,R,G,V,X,num)
    rows.append((R,den.bit_length()))
    binary+=(G&-G).bit_length()-1
j,R,G,V,X,num=best
print("literal prefix checks",tests,"nested checks",monotone,"aggregate actual binary",binary)
print("global worst",R,"bits",j.bit_length(),"J",j)
print("exact worst SHA256 compact [G,V,X,J,k]",sha256(json.dumps([str(i) for i in (G,V,X,j,num)],separators=(',',':')).encode()).hexdigest())
print("perR bits SHA256 compact",sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest())
