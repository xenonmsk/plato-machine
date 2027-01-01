"""Independent Cartesian substitution for (5) on rational data."""
from fractions import Fraction as Q
from itertools import product,permutations
from math import isqrt
if not __debug__: raise RuntimeError
def sqr(x): return x*x
def vadd(a,b):return tuple(x+y for x,y in zip(a,b))
def vmul(c,a):return tuple(c*x for x in a)
def sub(a,b):return vadd(a,vmul(-1,b))
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def wedge(a,b):return a[0]*b[1]-a[1]*b[0]
def norm(a):return dot(a,a)
def plus(A):return vadd(vadd(A[0],A[1]),A[2])
def exact(x):
    y=Q(isqrt(x.numerator),isqrt(x.denominator))
    assert y*y==x
    return y
def usqrt(x):
    return Q(isqrt((x.numerator*10**24)//x.denominator)+1,10**12)
def tri(q,v):
    assert plus(q)==plus(v)==(0,0)
    assert sum(wedge(a,b) for a,b in zip(q,v))==0
    side=lambda x,i:sub(x[(i+2)%3],x[(i+1)%3])
    z=[norm(side(q,i)) for i in range(3)]
    p=[1/exact(t)**3 for t in z];U=sum(1/exact(t)for t in z)
    f=[plus([vmul(p[(-i-j)%3],sub(q[j],q[i])) for j in range(3)]) for i in range(3)]
    I=sum(z)/3; K=sum(norm(t)for t in v)/2
    Id=2*sum(map(dot,q,v)); Idd=4*K-2*U
    assert I==sum(map(norm,q))
    assert Idd==4*K+2*sum(map(dot,q,f))
    w=2*sum(p)+(4*K+Idd)/I-(Id/I)**2
    # Cartesian directly differentiated, compared in the changed time
    acc=lambda t,td,tdd:I*tdd-Id*td-t*Idd+t*Id*Id/I+I*w*t
    for i,t in enumerate(z):
        x,u,g=(side(arr,i)for arr in (q,v,f))
        td=2*dot(x,u);tdd=2*norm(u)+2*dot(x,g)
        assert acc(t-I,td-Id,tdd-Idd)==I*I*(sum(p)-3*p[i])
    a,b=side(q,0),side(q,1)
    c,d=side(v,0),side(v,1);e,h=side(f,0),side(f,1)
    assert acc(wedge(a,b),wedge(c,b)+wedge(a,d),wedge(e,b)+2*wedge(c,d)+wedge(a,h))==0
count=0
for m,n in [(3,4),(5,12),(7,24),(20,21)]:
    for q in permutations([(Q(-m),Q(-n)),(Q(2*m),Q(-n)),(Q(-m),Q(2*n))]):
        for i,j,k in product((-1,0,1),repeat=3):
            v=[(Q(0),Q(0)) for _ in q]
            for a,b,r in [(0,1,i),(1,2,j),(0,2,k)]:
                dv=vmul(Q(r,30),sub(q[b],q[a]))
                v[a]=vadd(v[a],dv);v[b]=sub(v[b],dv)
            tri(q,v);count+=1
print(count,'Cartesian checks of all four equations')
assert sqr(Q('.71'))/Q(25,6)>Q('.12')
M=Q('1.35')*(6*Q(20,11)-8-4*sqr(Q('.29')))
assert M>Q('3.4')
P=sum(usqrt(1/x**3) for x in [Q('.12'),Q('1.38'),Q('1.5')])
assert P<Q('25.5') and Q('1.6')**2*Q('1.5')**3<9
assert Q('.12')*Q('25.5')-Q('1.6')<Q('3.4')*Q('.44')
u=Q('.44')
assert (1+Q('4.3')*u)**2*(1-2*u)>1 and 10*u+5*u*u+u**3<6
l=Q('.26')
assert 3/(2*(1-l+l*l))-1>Q('.85')
assert Q('.85')-Q('.5')==Q('.35') and Q('.85')+Q('.35')>1
print('Strict inequalities in Section 9 passed')
