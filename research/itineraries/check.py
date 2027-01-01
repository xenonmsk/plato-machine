from collections import defaultdict
from fractions import Fraction as Q
import itertools
class P(dict):
 def __init__(self,x=0):
    if isinstance(x,int):x={(0,0,0):x}
    super().__init__({k:c for k,c in x.items() if c})
 def __add__(a,b):
    b=P(b);return P({t:a.get(t,0)+b.get(t,0) for t in a.keys()|b.keys()})
 __radd__=__add__
 def __mul__(a,b):
    b=P(b);c=defaultdict(int)
    for (i,j,k),v in a.items():
        for (u,y,w),t in b.items():c[i+u,j+y,k+w]+=v*t
    return P(c)
 __rmul__=__mul__
 def __neg__(a):return P({i:-x for i,x in a.items()})
 def __sub__(a,b):return a+-P(b)
 def __rsub__(a,b):return P(b)+-a
 def __pow__(a,n):
    t=P(1)
    for _ in range(n):t=t*a
    return t
def vars3():
 return (P({key:1}) for key in [(1,0,0),(0,1,0),(0,0,1)])
def polys(a,b,c):
 s=a+b+c;r=a+b;t=a+c;u=b+c
 d=r*t*u;v=r*t+r*u+t*u
 n=[-a*(12*b*s+20*a*b+9*a*a),-b*(12*a*s+20*a*b+9*b*b),s*(6*s*s-3*r*s+18*a*b+2*a*a+2*b*b)]
 B=n[0]*u*u*(r*r+t*t)+n[1]*t*t*(r*r+u*u)+n[2]*r*r*(t*t+u*u)
 return s,r,d,v,B
def ratio(a,b):
 return min((Q(a.get(k,0),x),k) for k,x in b.items())
def count(w,n,signed):
    from collections import Counter
    return Counter(((w+w)[j:j+n], j%2 if signed else 0) for j in range(len(w)))
def comp(m,k):
    if k==1:
        yield (m,)
    else:
        for i in range(m+1):
            for rest in comp(m-i,k-1):yield (i,)+rest
def graph():
    from math import comb
    w='21231232321321'
    assert len(count(w,4,False))==14
    assert {k:m for k,m in count(w,3,True).items() if m>1}=={('212',0):2,('232',1):2}
    for m in range(1,5):
        original=count(w*m,4,True)
        signs=0
        seen=set()
        for a,b in itertools.product(comp(m,m),repeat=2):
            # The ten-cycle exits A through 21231, and B through 23213.
            v=''.join('21231'+'23'*j+'23213'+'21'*k for k,j in zip(a,b))
            assert v.startswith('2123') and len(v)==14*m
            assert count(v,4,True)==original
            assert all(v[i]!=v[i-1] for i in range(len(v)))
            if count(v,5,False)==count(w*m,5,False):
                assert v==w*m
                signs+=1
            seen.add(v)
        assert len(seen)==comb(2*m-1,m-1)**2 and signs==1
    print('Block construction and small exact counts verified.')
def margins():
    x,y,z=vars3()
    s,r,d,v,b=polys(x+y,y,z)
    diff=b*b-36*s*z*d**4
    assert b and min(b.values())>0 and diff and min(diff.values())>0
    assert all(sum(x)==14 for x in diff)
    H=Q(401,100);L=Q(133,100)
    t=Q(201,401)
    assert 2/(1+t)>=L and 2/(1-t)==H
    assert 501+3/(2*L)<503
    assert 2*H**3+(5*H-6)*H**2/9<13**2
    assert 6*170000>503**2*H
    assert 15**2*(501*H)*4*(H-1)/3<1400**2
    assert 2*1400*170000<2*10**9*Q(31,10)/13
    print('Polynomial bound and duration comparisons verified.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    graph()
    margins()
