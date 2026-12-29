"""Exact arithmetic checks accompanying Separation.tex, with no flow inputs."""
from fractions import Fraction as F
from itertools import combinations
from math import comb,gcd
from collections import Counter

def check(cond,reason):
    if not cond:raise ValueError(reason)

def exponent_table(n,d,H0,H1,endpoints):
    # M=R^u, H=c R^H0 M^H1. Each exponent is affine in u.
    out=[]
    for j in range(n+1):
        X=comb(n-j,2)
        powers=[2*d-(6+u)*j+(H0+H1*u-2)*X for u in endpoints]
        check(max(powers)<=0,'positive power')
        check(max(powers)<0 or X>0,'no saving from c')
        out.append(str(max(powers)))
    print('minor',n,'degree sum',d,'max R powers',','.join(out))

def det(a,b):return a[0]*b[1]-a[1]*b[0]
def area(a,b,c):return det((b[0]-a[0],b[1]-a[1]),(c[0]-a[0],c[1]-a[1]))
def mm(u,v):return u[0]*v[0]+u[1]*v[1]
def parabola_controls():
    total=0
    for a,b in [(1,3),(17,9),(4,-1),(0,1),(5,3)]:
        for c,d in [(c,d)for c in range(-18,19)for d in range(-18,19)if a*d-b*c==1][:3]:
            for alpha in [F(1,35),F(-1,17),F(13,400)]:
                for beta in [F(3,5),F(0)]:
                    # old coordinates p and a rational orthogonal change of axes
                    # with determinant one. Both maps apply to the observed data.
                    def point(u):
                        v=alpha*u*u+beta*u
                        p=(d*u-b*v,-c*u+a*v)
                        check(mm((a,b),p)==u and mm((c,d),p)==v,'unimodular coordinates')
                        return mm((F(3,5),F(4,5)),p),mm((F(-4,5),F(3,5)),p)
                    t=[F(-3),F(-1),F(1),F(2)]
                    pts=[point(u)for u in t]
                    for i,j,k in combinations(range(4),3):
                        check(area(pts[i],pts[j],pts[k])==alpha*(t[j]-t[i])*(t[k]-t[i])*(t[k]-t[j]),'area identity')
                        total+=1
    print('parabolic area identities',total)

def crt_controls():
    total=0
    for p in [2,3,5,7]:
        for j in range(1,5):
            M=p**j;L=p**((j+1)//2)
            for a,b in [(1,0),(p,1),(1,p),(1,-1),(2,-3),(3,2)]:
                check(gcd(a,b,M)==1,'primitive')
                roots={u%L for u in range(M) if u*(a*u+b)%M==0}
                check(len(roots)<=2,'root classes')
                if a%p==0:check(roots=={0},'nonunit case')
                total+=1
    print('prime-power controls',total)

def circle_counts():
    for R in (16,32,64,128,256):
        inside=Counter(i*i+j*j for i in range(-R,R+1)for j in range(-R,R+1)if i*i+j*j<=R*R)
        pairs=sum(n*n for n in inside.values())
        claimed=0
        for T in [2**j for j in range(1,10)if 2**j<=R//4]:
            count=sum(gcd(a,b)==1 for a in range(1,T+1)for b in range(1,T+1)if max(a,b)>T//2)
            check(count*10>T*T,'annulus')
            claimed+=count*(R//(2*T))**2
        check(claimed<pairs,'circle family')
        print('circle',R,'exact ordered pairs',pairs,'constructed subset',claimed)

exponent_table(7,12,F(4,5),F(1,15),[F(1,2),F(6,7)])
exponent_table(7,12,F(6,7),F(0),[F(6,7),F(1)])
exponent_table(8,14,F(20,21),F(1,21),[F(1,2),F(1)])
check(F(1,7)<F(1,6) and F(1,5)-F(1,15)<F(1,6),'angular sum')
parabola_controls()
crt_controls()
circle_counts()
