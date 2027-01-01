"""Directed proof at 11/50 by chords of the accumulated oscillator energy."""
from math import isqrt
if not __debug__:raise RuntimeError('Assertions required')
S=10**11
def up(a,b):
    return -(-a//b)
def ir(x):
    return isqrt(S**3//x)
def lower(y):
    return ir(S-y)+2*ir(S+up(y,2))
def upper(y):
    return ir(S-y)+2*ir(S+y//2)+3
def g(y):
    return 2*((S+2*y)*2*ir(S+up(y,2))-(2*S+y)*(ir(S-y)+1))*S//(y*(2*S+y))

def force(B,R,F,E,G,d):
    def part(x):
        return 2*x*x + 61*G*x + 6*x*max(0,61*F-x)-8800*B*B
    assert 400*R+61*G>0
    base=min(part(100*R),part(max(100*R,min(100*B,61*F))))//(6100*S)
    return base+10*(S+2*d)*R*max(0,100*R-61*E)//(61*d*(2*S+d))

def retained(b,B,area):
    # exp(-x) >= (1-x/128)^128. Seven squared lower bounds.
    e=max(0,S-up(area,128*B*B))
    for _ in range(7):
        e=e*e//S
    return b*b*e//S

def check(b,B,c,N=80,mesh=1000,renew=False):
    assert S%mesh==0 and S%1000==0
    b=b*S//1000; B=B*S//1000; c=c*S//1000
    assert S//2<c<S and c%2==0 and b<=B
    diff=isqrt(3*(S*S-c*c)//4)+1
    edge=ir(S-c)+ir(S+c//2-diff)+ir(S+c//2+diff)+3
    D=up(61*edge,100)+1
    assert 2*edge**2>25*S*S and D<b
    delta=S//mesh;Y=c
    while lower(Y)<=2*B:
        Y+=delta
        assert Y<S
    worst=0
    minimum=10**30
    Q=2*N*N
    for l in range(c,Y,delta):
        h=l+delta
        p=loss=Z=0
        amp=isqrt(S*(h-c))+1
        for i in range(1,N+1):
            w0=(i-1)*(N+i-1)
            w=i*(N+i)
            a0=l-up((l-c)*w0,Q)
            a=l-up((l-c)*w,Q)
            d=h-(h-c)*w0//Q
            F=lower(a);G=g(d);E=upper(d)
            rate=2*S-max(100*S//61,S*F//B)
            rate=max(rate,0)
            R=D
            for turn in range(1+int(renew)):
                k=force(B,R,F,E,G,d)
                minimum=min(minimum,k)
                assert k>0
                end=Z+k*(a0+a)*(w-w0)//(Q*S)
                den=isqrt(Z*S)+isqrt(end*S)
                assert den>0
                dt=up(2*B*B*amp*(w-w0),S*Q*den)
                trial=loss+dt*(2*p+rate*dt)
                if turn==0 and renew:
                    R=max(D,isqrt(max(0,retained(b,B,trial))))
                    if R==D:break
            p+=rate*dt;loss=trial;Z=end
        worst=max(loss,worst)
    margin=retained(b,B,worst)-D*D
    print(b//(S//1000),B//(S//1000),c//(S//1000),N,mesh,Y,D,minimum,up(worst,S*S),margin//S,flush=True)
    return margin>0

rows = [
    (2318, 2320, 630),
    (2320, 2325, 630),
    (2325, 2335, 630),
    (2335, 2350, 640),
    (2350, 2370, 650),
    (2370, 2400, 670),
    (2400, 2450, 680),
    (2450, 2525, 710),
    (2525, 2600, 740),
    (2600, 2700, 760),
    (2700, 2800, 780),
    (2800, 2900, 800),
    (2900, 3000, 820),
]

assert rows[0][0]==2318 and rows[-1][1]==3000
assert all(x[1]==y[0] for x,y in zip(rows,rows[1:]))
for row in rows:
    assert check(*row,N=144,mesh=1250,renew=True)
