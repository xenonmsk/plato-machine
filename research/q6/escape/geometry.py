"""Rational polynomial identity checks for the regularized round metric and the Lagrange projection.
No library dependencies. Each check reduces in a quotient with a monic quadratic relation.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import prod
class P(dict):
    def __add__(a,b):
        if not isinstance(b,P):b=P({(0,0,0):Q(b)})
        p=P(a)
        for k,v in b.items():p[k]=p.get(k,0)+v
        return P((k,v) for k,v in p.items() if v)
    __radd__=__add__
    def __neg__(a):return P((k,-v) for k,v in a.items())
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not isinstance(b,P):return P((k,v*b) for k,v in a.items())
        p=defaultdict(int)
        for i,v in a.items():
            for j,w in b.items():
                p[tuple(x+y for x,y in zip(i,j))]+=v*w
        return P((k,v) for k,v in p.items() if v)
    __rmul__=__mul__
    def __truediv__(a,b):return a*Q(1,b)
    def __pow__(a,n):return prod([a]*n,start=P({(0,0,0):1}))
    def modulo(a,zz):
        p=P()
        for (i,j,k),v in a.items():
            p=p+(P({(i,j,k%2):v})*zz**(k//2))
        return p
x,y,z=[P({tuple(int(i==j) for i in range(3)):1}) for j in range(3)]
def check(q,zz):
    if q.modulo(zz):raise ArithmeticError(str(q.modulo(zz))[:150])
def metric():
    u=x,y,z
    b=[t*t for t in u]
    T=1+sum(t*t for t in b)
    D=prod(1-t for t in b)
    tangents=[(-y,x,0),(-z,0,x),(0,-z,y)]
    basis=tangents+[tuple(i+j for i,j in zip(a,b)) for a,b in combinations(tangents,2)]
    for v in basis:
        dT=4*sum(a**3*t for a,t in zip(u,v))
        dw=[3*(-4*a*t*(1-a*a)*T-(1-a*a)**2*dT) for a,t in zip(u,v)]
        dh=(v[0]*y*z+x*v[1]*z+x*y*v[2])*T-x*y*z*dT
        poly=2*sum(t*t for t in dw)+144*dh*dh-144*D*T*T*sum(t*t for t in v)
        check(poly,1-x*x-y*y)
    print('round metric, 3 spanning tangent rotations and 3 polarizations')
def projection():
    u=x,y,-x-y;c=z;R=sum(t*t for t in u);m=sum(t**3 for t in u)
    b=[t*t-R/3 for t in u]
    zz=(1-R)/3
    def project(v):return [a-sum(v)/3 for a in v]
    delta=[2*c*a+d for a,d in zip(u,b)]
    q=prod(delta);N=sum(a*a for a in delta)
    check(N-4*c*c*R-4*c*m-R*R/6,zz)
    check(q-8*c**3*m/3-2*c*c*R*R/3-c*R*m/3+R**3/108-m*m/9,zz)
    t=project([(c+i)*j for i,j in zip(u,delta)])
    w=project([(c+i)*j*j for i,j in zip(u,delta)])
    for i in range(3):
        check(t[i]-(Q(2,3)-R/2)*u[i]-3*c*b[i],zz)
        check(w[i]-(8*c*c*R/3+5*c*m/3+R*R/36)*u[i]-(4*c**3+c*R/2+m/3)*b[i],zz)
    print('zero-mean projection and both invariants N,q on the Lagrange chart')
if __name__=='__main__':metric();projection()
