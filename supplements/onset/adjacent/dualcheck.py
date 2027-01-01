"""Analytic scalar comparison on both sides of any initial time."""
if __name__=="__main__" and __package__ is None:
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parent))
from shape import S,L,H,level,up,isqrt,ir,ru
from collections import Counter
if not __debug__: raise RuntimeError('Assertions required')
C=isqrt(2*S*S)
H2=H-2*S
B=2*S-L
D=7*S//2
assert D**2>4*S*(H-S)

def max_pot(m,I):
    # integer m in length units, I in squared length units
    if I<=m*m:return up(3*S*S,m)
    if I<=2*m*m:return up(2*S*S,m)+S*S//isqrt(3*I-2*m*m)+1
    r=isqrt((6*I-3*m*m)//4)
    return up(S*S,m)+up(8*r*S*S,4*r*r-m*m)

def check(u,v,f,g,U,V,w,N):
    rl=f*S//V
    rh=up(g*S,U)
    if rh*H<3*S*S:return 'height'
    # initial normalized expansion speed lower and upper bounds
    dl=isqrt(max(0,2*(U-S)*S-up(w*S,rl)**2))
    dh=isqrt(2*(V-S)*S)+1
    T=isqrt((S*S-(3*S**3//(H*rh))**2)*S//H2)+1
    loss=up(H2*T,S)-dl
    if loss<0:return 'initial'
    # generic lower spread on both time directions
    m0=C*u//S
    drift=up(w*(isqrt(S*S-u*u)+1),rl)
    for sign in (-1,1):
        m=m0
        if sign>0:
            s=dl
            speed=u*dl//S-drift
        else:
            s=-dh
            speed=-up(v*dh,S)-drift
        speed=speed*(C+(speed<0))//S
        for i in range(1,1+min(N//2,T*N//S)):
            l=m-up(D,N)
            if l<S//8:break
            acc=up(3*S**4,rl*l*l)
            m+=(2*speed*N-acc)//(2*N*N)
            speed-=up(acc,N)
            if m<=0:break
            I=S*S+(2*s*S*i*N-B*S*i*i)//(N*N)
            pot=up(max_pot(m,I)*S,rl)
            if sign>0:
                if pot<L:return 'floor'
            else:
                loss-=max(H-pot,0)*(N*T-S*i)//(N*N*T)
                if loss<0:return 'deficit'
    return None

def main():
    report=Counter()
    for i in range(80,142):
        l=i*S//200;h=min((i+1)*S//200,S*708//1000)
        # universal shape height range by convexity, no dependence on angle
        f=ir(up(2*h*h,S))+2*ir(3*S//2-l*l//S)
        f=max(f,3*S)
        # for u>=.4, F <= 4.1 via collinear at u=.4
        g=41*S//10
        w=level(i)
        def resolve(f,g,U,V,n):
            test=check(l,h,f,g,U,V,w,180 if n==0 else 300)
            if test:
                report[(n,test)]+=1
                return
            assert n<14,(i,l,h,f,g,U,V,w)
            a=(f+g)//2
            b=(U+V)//2
            if (g-f)>6*(V-U):
                resolve(f,a,U,V,n+1)
                resolve(a,g,U,V,n+1)
            else:
                resolve(f,g,U,b,n+1)
                resolve(f,g,b,V,n+1)
        for U in range(L,H,S//100):
            resolve(f,g,U,U+S//100,0)
    print(sum(report.values()),'leaves')
    print(sorted(report.items()))

if __name__=='__main__':main()
