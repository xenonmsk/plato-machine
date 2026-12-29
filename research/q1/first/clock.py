"""Independent two-ended clock enclosure for matched physical flights.

Requires sibling geometry.py. The input is only the eight data files.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from geometry import (ROOT,S,B,node,ball,split,add,sub,scale,rat,
                      complex_product,separation,norm,dot,substep,ONE)
ZERO=B(0,0)
ORIGIN=(ZERO,ZERO)


def end_in_chart(q,i,a):
    if i==a:
        return q
    # Move the terminal node into the preceding cyclic chart. Both lifts give
    # precisely the same derivatives of the physical separation b.
    z,w,u,v=split(q)
    p,x=[None]*3,[None]*3
    p[i],x[i]=rat(v,2,3),rat(u,2,3)
    j,k=(i+1)%3,(i+2)%3
    x[j]=sub(rat(separation(z),1,2),rat(u,1,3))
    p[j]=sub(scale(complex_product(z,w),norm(z).recip()),rat(v,1,3))
    x[k],p[k]=rat(add(x[i],x[j]),-1),rat(add(p[i],p[j]),-1)
    j,k=(a+1)%3,(a+2)%3
    r,d=sub(x[j],x[k]),sub(p[j],p[k])
    b=norm(r).root()
    if r[0].r>0:
        c=(b+r[0]).rat(1,2).root()
        z=c,(r[1]*c.recip()).rat(1,2)
    else:
        c=(b-r[0]).rat(1,2).root()
        z=(r[1]*c.recip()).rat(1,2),c
    w=rat(complex_product(d,(z[0],-z[1])),1,2)
    return z+w+rat(x[a],3,2)+rat(p[a],3,2)


def scalar(t,z,k):
    r=ORIGIN
    for i in range(k+1):
        r=add(r,scale(z[k-i],t[i]))
    return r


def conv(f,g,k):
    a=ZERO
    for i in range(k+1):
        a=a+f[i]*g[k-i]
    return a


def square(f,k):
    a=ZERO
    for i in range((k+1)//2):
        a=a+dot(f[i],f[k-i])
    a=a.rat(2)
    return a if k%2 else a+norm(f[k//2])


class Radial:
    def __init__(self):
        self.x=[]
        self.y=[]
        self.p=[]
        self.c=[]

    def update(self,x,k):
        self.x.append(x)
        self.y.append(square(self.x,k))
        # 2Yf'=-aY'f for a in {1,3}. The temporal powers are the
        # same mathematical identity as in the supplement.
        if k==0:
            inv=self.y[0].root().recip()
            self.p.append(inv)
            self.inv=self.y[0].recip()
            self.c.append(inv*self.inv)
        else:
            a=b=ZERO
            for i in range(1,k+1):
                a=a+(self.y[i]*self.p[k-i]).rat(2*k-i)
                b=b+(self.y[i]*self.c[k-i]).rat(2*k+i)
            self.p.append((-a*self.inv).rat(1,2*k))
            self.c.append((-b*self.inv).rat(1,2*k))
        return self.p[k],scalar(self.c,self.x,k)


def radius_jet(q,h,degree,full=False):
    # At normalized time s, the k-th coefficient is h^k times the k-th
    # regular derivative divided by k!. The last nonzero index needed
    # for z is one higher than the one needed for w.

    z0,w0,u0,v0=split(q)
    z,w,u,v=[z0],[w0],[u0],[v0]
    vl,vr=Radial(),Radial()
    b,g,delta,acc,tide=[],[],[],[],[]
    for k in range(degree-1):
        b.append(square(z,k))
        r=ORIGIN
        for i in range((k+1)//2):
            r=add(r,complex_product(z[i],z[k-i]))
        if k%2==0:
            r=add(r,rat(separation(z[k//2]),1,2))
        left,A=vl.update(sub(u[k],r),k)
        right,C=vr.update(add(u[k],r),k)
        g.append(left+right-square(v,k).rat(1,3)-(ZERO if k else ONE))
        delta.append(sub(A,C))
        acc.append(add(A,C))
        r=ORIGIN
        for i in range(k+1):
            r=add(r,complex_product((z[i][0],-z[i][1]),delta[k-i]))
        tide.append(r)
        dt=h.rat(1,k+1)
        z.append(scale(w[k],dt))
        w.append(scale(add(scalar(g,z,k),rat(scalar(b,tide,k),1,2)),dt))
        u.append(scale(scalar(b,v,k),dt))
        v.append(scale(scalar(b,acc,k),dt.rat(-3,2)))
    if full:
        return [z[k]+tuple(w[k])+tuple(u[k])+tuple(v[k]) for k in range(1,degree)],b
    z.append(scale(w[-1],h.rat(1,degree)))
    b.extend((square(z,degree-1),square(z,degree)))
    return b


def short_integral(q,h,n,p):
    t=ZERO
    dt=h.rat(1,n)
    assert dt.l>0 and p>=4
    for k in range(n):
        box,_=substep(q,dt)
        if k+1<n:
            # All eight state variables: polynomial degree p-1 plus
            # order p evaluated on the whole tube, component by component.
            a,b=radius_jet(q,dt,p,True)
            c,d=radius_jet(box,dt,p+1,True)
            q=[sum(ti,y) for y,ti in zip(q,zip(*a,c[-1]))]
        else:
            # Last substep of a half: no further propagated state needed.
            b=radius_jet(q,dt,p-2)
            d=radius_jet(box,dt,p-1)
        # t'=b, so the time polynomial uses b through degree p-2,
        # and its order p error uses degree p-1 of b on the tube.
        t=t+dt*sum((b[j].rat(1,j+1) for j in range(p-1)),d[-1].rat(1,p))
    return t


def bisect_integral(q,end,h,n,p):
    # Each segment is integrated from both of its given end boxes towards
    # its regular midpoint. Reversing w and v preserves the second-order
    # field and makes b run backwards along the same exact physical arc.

    z,w,u,v=split(end)
    rev=tuple(z)+rat(w,-1)+tuple(u)+rat(v,-1)
    return short_integral(q,h.rat(1,2),n,p)+short_integral(rev,h.rat(1,2),n,p)



def matched(path):
    t=path.read_text(encoding='ascii').split()
    assert len(t)==2236 and int(t[0])==123
    a=list(map(float,t[12:]))
    nodes=[a[18*i:18*(i+1)] for i in range(123)]
    delta=ball(a[-8],a[-3])
    boxes=[node(row) for row in nodes]
    total=ZERO
    steps=0
    for j in range(122):
        h=ball(nodes[j][1])
        if j==121:
            h=h+delta
        end=end_in_chart(boxes[j+1],int(nodes[j+1][0]),int(nodes[j][0]))
        n=2 if (13<=j<=39 or 82<=j<=93) else 4
        dt=bisect_integral(boxes[j],end,h,n,8)
        assert dt.l>0
        total=total+dt
        steps+=2*n
    lower,upper=((941733205,941733215),(941735041,941735051))[int(path.stem[3])]
    print(path.stem,steps,'steps, clock in',
          ((total.l*10**12-1)//S,total.r*10**12//S+1),'/10^12',flush=True)
    assert lower*S < total.l*10**8 <= total.r*10**8 < upper*S, 'clock range'
    return steps


if __name__=='__main__':
    paths=sorted(ROOT.glob('arc???.dat'))
    assert len(paths)==8
    count=sum(matched(path) for path in paths)
    print('All eight conditional clock bands passed with',count,'substeps.')
