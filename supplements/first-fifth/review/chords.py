"""Directed proof at 1/5 by chords of the accumulated oscillator energy."""
from math import isqrt
if not __debug__:raise RuntimeError('Assertions required')
S=10**9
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
    # r5 is 5 times the actual radius, preserving the exact kink 3F.
    def part(r5):
        return 10*r5*r5+15*G*r5+30*r5*max(0,3*F-r5)-100*B*B
    assert 20*R+3*G>0
    base=min(part(5*R),part(max(5*R,min(5*B,3*F))))//(75*S)
    return base+10*(S+2*d)*R*max(0,5*R-3*E)//(3*d*(2*S+d))

def check(b,B,c,N=80,mesh=1000,renew=False):
    assert S%mesh==0 and S%1000==0
    b=b*S//1000; B=B*S//1000; c=c*S//1000
    assert S//2<c<S and c%2==0 and b<=B
    diff=isqrt(3*(S*S-c*c)//4)+1
    edge=ir(S-c)+ir(S+c//2-diff)+ir(S+c//2+diff)+3
    D=up(3*edge,5)+1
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
            rate=2*S-max(5*S//3,S*F//B)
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
                    R=max(D,isqrt(max(0,b*b-up(trial,S))))
                    if R==D:break
            p+=rate*dt;loss=trial;Z=end
        worst=max(loss,worst)
    margin=b*b-D*D-up(worst,S)
    print(b//(S//1000),B//(S//1000),c//(S//1000),N,mesh,Y,D,minimum,up(worst,S*S),margin//S,flush=True)
    return margin>0
if __name__=='__main__':
    print("b,B,c permille, steps, rho grid, Y,D,k,loss,margin per billion")
    rows=[(2270,2272,650),(2272,2276,650),(2276,2282,650),
       (2282,2290,650),(2290,2305,650),(2305,2325,650),(2325,2355,665),
       (2355,2400,680),(2400,2460,700),(2460,2550,725),(2550,2650,740),
       (2650,2750,765),(2750,2850,790),(2850,2950,810),(2950,3000,830)]
    assert rows[0][0]==2270 and rows[-1][1]==3000
    assert all(i[1]==j[0] for i,j in zip(rows,rows[1:]))
    assert all([check(*r) for r in rows])

    print("Optional extension by running radius bounds")
    extra=[(2260,2262,650),(2262,2265,650),(2265,2270,650)]
    assert extra[0][0]==2260 and extra[-1][1]==rows[0][0]
    assert all(x[1]==y[0] for x,y in zip(extra,extra[1:]))
    assert all([check(*r,N=144,mesh=2000,renew=True) for r in extra])
