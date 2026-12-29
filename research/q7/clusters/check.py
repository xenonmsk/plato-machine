"""Diagnostics for the spacing model x_i=i(i-1), w_i=d/(i-1/2).

All sweeps use integer endpoints. Two directed sweeps enclose the model
statistics. Only presentation of dimensionless ratios uses floats. The
model is an arithmetic control, not a three-body integration.
"""
from math import log
from fractions import Fraction as F

S=10**8
def require(x):
    if not x:raise ArithmeticError('control failed')
def sweep(n,d,outer):
    end=n*(n-1)*S
    events={}
    for j in range(1,n+1):
        c=S*j*(j-1)
        a,b=2*S*d.numerator,(2*j-1)*d.denominator
        w=(a+b-1 if outer else a)//b
        l=max(0,c-w);r=min(end,c+w)
        require(l<=r)
        events[l]=events.get(l,0)+1
        events[r]=events.get(r,0)-1
    counts={};before=0;k=0
    for x,dk in sorted(events.items()):
        if before<x:
            require(k>=0)
            counts[k]=counts.get(k,0)+x-before
        k+=dk;before=x
    require(k==0 and before==end and sum(counts.values())==end)
    return (end-counts.get(0,0),end-counts.get(0,0)-counts.get(1,0),
            sum(z*t for z,t in counts.items()),
            sum(z*(z-1)*t for z,t in counts.items()),max(counts))
def bounds(n,d):
    a,b=(sweep(n,d,o) for o in (False,True))
    require(all(x<=y for x,y in zip(a,b)))
    require(all(y-x<=2*n**3 for x,y in zip(a[:4],b[:4])))
    return a,b
for d in [F(74999,100000),F(3,4),F(75001,100000)]:
    lo,hi=bounds(11,d)
    if d<=F(3,4):require(hi[1]==0)
    else:require(lo[1]>0)
print('Onset bracket checked at 0.74999, 0.75 and 0.75001')
print('J    N      union/(d log J)  mean/union  double/d  factorial/(d J)  max/J')
for j in (8,32,128):
    n=j*j;d=j**3
    a,b=bounds(n,F(d))
    require(a[-1]==b[-1] and b[-1]<=2*j)
    r,s,e,f,k=a
    print(j,n,*(f'{x:.6f}'for x in [r/(S*d*log(j)),e/r,s/(S*d),f/(S*d*j),k/j]))
print('Limits',*(f'{x:.6f}'for x in [1,3,1+log(2),1.5*(3*4**(1/3)-1),4**(1/3)]))
