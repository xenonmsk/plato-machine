"""A separate half-angle comparison for the peak radius.
The loss integral uses a triangular weight with one rational denominator.
Only the standard library is required.
"""
from math import isqrt
if not __debug__: raise RuntimeError("Enable assertions")
S=10**9
def up(a,b):
    return -(-a//b)
def inv(x):
    return isqrt(S**3//x)
def f(x):
    return inv(S-x)+2*inv(S+up(x,2))
def g(x):
    diff=(S+2*x)*inv(S+up(x,2))*2-(inv(S-x)+1)*(2*S+x)
    return (2*diff*S)//(x*(2*S+x))
def check(low,high,cut,N=125):
    b=low*S//1000; B=high*S//1000;c=cut*S//1000
    assert b<=B and c>S//2
    assert S%2000==0 and 0<c<S and c%2==0
    # E(c) via the two collinear square distances
    d=isqrt(3*(S*S-c*c)//4)+1
    edge=inv(S-c)+inv(S+c//2-d)+inv(S+c//2+d)+3
    # the outer sum increases with d
    D=up(59*edge,100)+1
    assert 5*5*S*S < 2*edge*edge and D<b
    step=S//500
    Y=c
    while f(Y)<=2*B:
        Y+=step
        assert Y<S
    # Lower bound for restoring coefficient on a Cartesian interval grid
    K=None
    for a in range(c,Y,S//1000):
        v=g(a+S//1000)
        F=f(a)
        R=D
        while R<B:
            P=min(R+S//2000,B)
            num=200*R*R+59*min(R*v,P*v)+6*R*max(0,59*F-100*P)-72*B*B
            bound=num//(59*S)
            K=bound if K is None else min(K,bound)
            R=P
    assert K>0
    worst=0
    for l in range(c,Y,step):
        h=l+step
        # Square of the upper transformed endpoint (h-c)/(h+c)
        a=h-c; d=h+c
        total=0
        for j in range(1,N+1):
            # upper integration over 0 <= t <= sqrt(a/d)
            # lower y at right endpoint and denominator at left
            D0=d*N*N
            x=max(c,l*(D0-a*j*j)//(D0+a*j*j))
            pot=max(100*S//59, S*f(x)//B)
            rate=max(0,2*S-pot)
            total+=(2*(N-j)+1)*up(rate*D0*D0,(D0+a*(j-1)**2)**2)
        loss=up(4*B**4*a*total,K*d*N*N*S**2)
        worst=max(loss,worst)
    margin=b*b-D*D-worst
    print(low,high,cut,D,K,worst//S+1,margin//S,flush=True)
    assert margin>0
    return margin//S
grid=[(2237,2245,640),(2245,2260,640),(2260,2280,640),
      (2280,2320,660),(2320,2370,680),(2370,2440,700),
      (2440,2520,730),(2520,2620,760),(2620,2730,780),
      (2730,2840,800),(2840,2950,820),(2950,3000,830)]
if __name__=='__main__':
    print("B lower, B upper, cut (per mille), D upper, K lower, loss upper, margin lower (per billion)")
    assert grid[0][0]==2237 and grid[-1][1]==3000
    assert all(x[1]==y[0] for x,y in zip(grid,grid[1:]))
    print('min',min(check(*row) for row in grid))
    print('Additional comparison below 2.237')
    print('extra min',min(check(a,b,640,180) for a,b in [(2225,2228),(2228,2230),(2230,2234),(2234,2237)]))
