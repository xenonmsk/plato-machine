"""Peak reduction using a single extremal shape on a full physical orbit."""
from fractions import Fraction as Q
from math import isqrt
if not __debug__: raise RuntimeError("Enable assertions")
L, H = Q(100,59), Q(100,41)
S = 10**10
def dn(x):return int((x.numerator*S)//x.denominator)
def up(x):return -dn(-x)
def lower_root(x):return Q(isqrt(S**2*x.numerator//x.denominator),S)
def upper_root(x):return lower_root(x)+Q(1,S)
def f(y):return lower_root(1/(1-y))+2*lower_root(1/(1+y/2))
def edge(y):return upper_root(1/(1-y))+2*upper_root(3*(1+y))/(1+2*y)
def gl(y):return 2*((1+2*y)*lower_root(1/(1+y/2))/(1+y/2)-upper_root(1/(1-y)))/y
def force(c,Y,D,B):
    values=[]
    for j in range(int(5000*c),int(5000*Y)):
        a,b=Q(j,5000),Q(j+1,5000)
        v=gl(b)
        F=f(a)
        assert 4*L*D+v>0
        kink=max(D,min(B,F/L))
        for r in (D,kink):
            values.append(dn(2*L*r*r+v*r+6*r*max(0,F-L*r)-4*(2-L)*B*B))
    return Q(min(values),S)

def loss(c,Y,B,K,n=128):
    P=int(c*1000)
    worst=0
    while P<int(Y*1000):
        l,h=Q(P,1000),Q(P+1,1000)
        ratio=(h-c)/h
        tail=0;total=0
        for i in range(n,0,-1):
            v=Q(i*i,n*n)
            dt=up(upper_root(4*B**4*ratio/(K*(2-v*ratio)))/n)
            height=max(L,f(l-(l-c)*v)/B)
            rate=up(max(Q(0),2-height))
            total+=rate*dt*(2*tail+dt)
            tail+=dt
        worst=max(worst,total)
        P+=1
    return Q(worst,S**3)
def test(low,high,cut,n):
    b,B,c=Q(low,1000),Q(high,1000),Q(cut,1000)
    D=Q(up(edge(c)/L)+1,S)
    assert Q(1,2)<c and D<b
    i=cut+1
    while f(Q(i,1000))<=2*B:i+=1
    Y=Q(i,1000)
    K=force(c,Y,D,B)
    assert K>0
    G=loss(c,Y,B,K,n)
    margin=b*b-D*D-G
    print(low,high,cut,i,up(D),dn(K),up(G),dn(margin),flush=True)
    return margin>0
rows=[(2237,2245,640,128),(2245,2260,640,96),(2260,2280,640,80),(2280,2320,660,64),(2320,2370,680,64),(2370,2440,700,48),(2440,2520,730,48),(2520,2620,760,48),(2620,2730,780,48),(2730,2840,800,48),(2840,2950,820,48),(2950,3000,830,48)]
if __name__=="__main__":
    print('B bounds, c and Y in thousandths, D K loss margin scaled by',S)
    assert all(x[1]==y[0] for x,y in zip(rows,rows[1:]))
    assert all([test(*args) for args in rows])
