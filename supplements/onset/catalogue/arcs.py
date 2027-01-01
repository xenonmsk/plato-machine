"""Integer outward enclosures via three cyclic vectors. No integration libraries."""
from fractions import Fraction as Q
from math import isqrt,ceil
from pathlib import Path
import json,sys
if not __debug__:raise SystemExit('assertions required')
F=1<<156
def rnd(q):return q.numerator*F//q.denominator
def box(a,b):return (rnd(a),-rnd(-b))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def prod(a,b):
    p,q,r,s=a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]
    return min(p,q,r,s)//F,-(-max(p,q,r,s)//F)
def div(a,n):return a[0]//n,-(-a[1]//n)
def inv(a):
    assert a[0]>0
    return F*F//a[1],-(-F*F//a[0])
def rr(a):
    assert a[0]>0
    return isqrt(a[0]*F),isqrt(a[1]*F)+1
def absup(x):return max(-x[0],x[1])
def pad(x,m):return x[0]-m,x[1]+m
def total(seq):
    l=r=0
    for a,b in seq:l+=a;r+=b
    return l,r
def dot(x,y):return add(prod(x[0],y[0]),prod(x[1],y[1]))
def pot(r):return total(inv(rr(dot(a,a))) for a in r)
def pairs(a):return [tuple(sub(s,t) for s,t in zip(a[i],a[(i+1)%3])) for i in range(3)]
def state(c,width):
    x,y,a,b,d,e=[box(Q(v)-width,Q(v)+width) for v in c]
    zero=(0,0)
    r=pairs([(x,zero),(y,zero),(sub(zero,add(x,y)),zero)])
    v=[(a,b),(d,e),(sub(zero,add(a,d)),sub(zero,add(b,e)))]
    E=sub(pot(r),div(total(dot(w,w) for w in v),2))
    assert E[0]>0
    return r,pairs(v),E
def tube(r,v,H):
    # Strict displacement enclosure. No velocity term in the force.
    disp=[(max(map(absup,vi))+H-1)//H+1 for vi in v]
    for _ in range(20):
        hull=[tuple(pad(z,d) for z in ri) for ri,d in zip(r,disp)]
        a=[inv(dot(u,u))[1] for u in hull]
        f=[sum(a)+b for b in a]
        goal=[max(map(absup,vi))//H+t//(2*H*H)+3 for vi,t in zip(v,f)]
        if all(i>j for i,j in zip(disp,goal)):
            return hull,[tuple(pad(z,t//H+1) for z in vi) for vi,t in zip(v,f)]
        disp=[max(i,11*j//10+2) for i,j in zip(disp,goal)]
    raise ArithmeticError('tube')
def jet(r,v,H,K):
    # h=1/H. X has h-scaled Taylor coefficients of the three positions.
    X=[[p,tuple(div(t,H) for t in q)] for p,q in zip(r,v)]
    s=[[] for i in r];b=[[] for i in r]
    for n in range(K-1):
        field=[]
        for i in range(3):
            x,w,z=X[i],s[i],b[i]
            w.append(total(dot(x[j],x[n-j]) for j in range(n+1)))
            if n==0:
                z.append(inv(prod(w[0],rr(w[0]))))
            else:
                # 2 s b' + 3 s' b = 0 for b=s^(-3/2)
                l=u=0
                for j in range(1,n+1):
                    a,c=prod(w[j],z[n-j])
                    l+=(2*n+j)*a;u+=(2*n+j)*c
                z.append(div(prod((-u,-l),inv(w[0])),2*n))
            field.append([total(prod(x[j][k],z[n-j]) for j in range(n+1)) for k in (0,1)])
        for i in range(3):
            X[i].append(tuple(div(sub(add(field[(i+1)%3][k],field[(i+2)%3][k]),add(field[i][k],field[i][k])),H*H*(n+2)*(n+1)) for k in (0,1)))
    return X
def step(r,v,H,K):
    R,V=tube(r,v,H)
    x=jet(r,v,H,K-1);z=jet(R,V,H,K)
    out=[];vel=[]
    for p,q in zip(x,z):
        row=p+[q[-1]]
        out.append(tuple(total(w[k] for w in row) for k in (0,1)))
        vel.append(tuple((H*sum(j*w[k][0] for j,w in enumerate(row)),H*sum(j*w[k][1] for j,w in enumerate(row))) for k in (0,1)))
    return out,vel
def prove(c,width,n,H,K):
    r,v,E=state(c,width)
    for i in range(n):r,v=step(r,v,H,K)
    a,b=prod(add(E,E),inv(pot(r)))
    assert 0<a<=b
    return max(a-F,F-b),a,b
def main():
    H,K,width=map(int,sys.argv[1:4])
    for row in json.loads(Path('targets.json').read_text()):
        if len(sys.argv)>4 and row['id'] not in sys.argv[4:]:continue
        n=ceil(Q(row["exit"])*H)+1
        try:
            a,b,c=prove(row['initial'],Q(1,10**width),n,H,K)
            print(row['id'],n,H,K,width,a*10**10//F,b,c,'pass' if 200*a>101*F else 'unknown',flush=True)
        except (ArithmeticError,AssertionError) as e:
            print(row['id'],'split',type(e).__name__,flush=True)
if __name__=='__main__':main()
