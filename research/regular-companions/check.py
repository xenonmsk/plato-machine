"""Exact checks for Regular companions on three rational parameter curves.
Use Python 3.10 or later with SymPy. No statement about global heights is
inferred from a finite search. The argument is given in Companions.tex.
"""
if not __debug__: raise RuntimeError('Assertions must be enabled.')
from fractions import Fraction as Q
from itertools import combinations,product
from math import prod,isqrt
import sympy as S
u,v,T=S.symbols("u v T")
F1=[3*v**2-2*v+2,3*v**2+2*v+2,9*v**4+4,27*v**4-32*v**2+12,
    27*v**6-18*v**4-8*v**3-12*v**2+8,27*v**6-18*v**4+8*v**3-12*v**2+8]
F2=[u*u+u+1,3*u*u+2*u+4,7*u*u+10*u+4,9*u*u+13*u+5,u**4+18*u**3+10*u*u-12*u-8,
    3*u**4+3*u**3+7*u*u+10*u+4,7*u**4+13*u**3+19*u*u+18*u+6]
F3=[v*v+27,3*v*v+1,v**4-4*v**3+22*v**2-12*v+9,v**4-54*v**2-27,
    v**4+18*v**2-3,v**4+4*v**3+22*v**2+12*v+9]
R1=(0,1560,1638,2730,8190)
R2=(0,1134,1386,2058,3402)
maps=[(-(3*u**2+4*u-1)/(3*u**2+8*u+3),2*u/((u+1)*(3*u+1))),
      (u*(2*u+1)/((u+1)*(u+2)),-(u**2-2*u-2)/(u*(u+2))),
      (-(2*u+1)/(u**2+u+1),(u**2+4*u+1)/(u**2-1))]
def primitive_part(t):
    a,b=S.together(t).as_numer_denom()
    c,g=S.factor_list(S.Poly(a,u)*S.Poly(b,u))
    g=[(h.as_expr(),k)for h,k in g]
    d=(-1 if c<0 else 1)*prod(p for p,k in S.factorint(abs(int(c))).items() if k%2)
    return S.Poly(d*prod(h for h,j in g if j%2),u)
def H(A,j,k):
    return sum(int(c)*j**i*k**(A.degree()-i) for i,c in enumerate(reversed(A.all_coeffs())))
def sqrt(a):
    u=isqrt(a);assert u*u==a
    return u
def boundary():
    for i,(r,t) in enumerate(maps):
        s=S.cancel((r**2*(1+t)+t-1)/(r**2*(t-1)-t-1))
        x,y,z=[S.factor((w-1/w)/2) for w in (t,s,r)]
        a,b,c,d=[S.factor(h)for h in (x*y*z,x/y/z,y/x/z,z/x/y)]
        assert S.cancel(a*b*c*d)==1
        h=[-1-r+s-r*s-t-r*t-s*t+r*s*t,1+r-s+r*s-t-r*t-s*t+r*s*t,
           1-r-s-r*s+t-r*t+s*t+r*s*t,-1+r+s+r*s+t-r*t+s*t+r*s*t]
        e=S.factor(prod(S.factor(j)for j in h)/(8*prod(S.factor(w*(w*w-1))for w in (r,s,t))))
        f=S.factor(prod(S.factor(t)for t in [a-x-y-z,a-x+y+z,a+x-y+z,a+x+y-z])/(4*a*S.factor(1+x*x)*S.factor(1+y*y)*S.factor(1+z*z)))
        P,B,C=[primitive_part(t) for t in (a*e,a*f,1+e*f)]
        q=[-prod(F1).subs(v,u+1),prod(F2),-prod(F3).subs(v,2*u+1)][i]
        assert S.expand(q-[1,1,2**20][i]*B.as_expr())==0
        assert not S.ground_roots(B)
        assert [A.degree()for A in (P,B,C)]==[[4,24,40],[4,20,32],[4,20,32]][i]
        assert (P*B*C).is_sqf and int(B.LC())==[-1594323,3969,-3][i]
        pts=[[(0,1),(-2,1),(-1,3),(-5,3)],[(1,1),(-2,3),(-4,5),(1,0)],[]][i]
        print("Family",i+1, "leading q", B.LC())
        for j,k in pts:
            m=[sqrt(H(A,j,k)) for A in (P,B,C)]
            assert min(m)>0
            obs=[S.cancel(a).subs(u,S.Rational(j,k)) if k else S.limit(a,u,S.oo) for a in (r,s,t)]
            assert any(z in (0,1,-1,S.zoo,S.oo,-S.oo) for z in obs)
            print(" boundary",j,k,*m)
        for indices in [(1,),(0,1),(1,2),(0,1,2)]:
            b=sum((P,B,C)[j].degree()for j in indices)
            print(' indices',indices,'genus',1+(b-4)*2**len(indices)//4,'count',len(pts)*2**len(indices))
    x,y,z=S.symbols("x y z")
    a,b,c,d=x*y*z,x/y/z,y/x/z,z/x/y
    s1=a+b+c+d;s2=sum(t*w for t,w in combinations([a,b,c,d],2));s3=1/a+1/b+1/c+1/d
    f=prod([a-x-y-z,a-x+y+z,a+x-y+z,a+x+y-z])/(4*a*(1+x*x)*(1+y*y)*(1+z*z))
    assert S.cancel(s1*s1-4*s2-8-4*(s1+s3)*f)==0
    for a,b,c,d in [(a,b,c,d),(b,a,d,c),(c,d,a,b),(d,c,b,a)]:
        assert S.cancel((2*a*b*c+a+b+c-d)**2-4*(1+a*b)*(1+a*c)*(1+b*c)*(1+d*f))==0
def algebra():
    A=F1[0]*F1[1];B=F1[2]
    for t in [F1[3]-7*B+4*A,A-B-8*v**2,5*B-3*A-2*(3*v*v-2)**2,3*A-B-2*(3*v*v+2)**2,21*B-13*A-8*(v*v-1)*(9*v*v-4)]:assert S.expand(t)==0
    A=F2[0]*F2[2];B=F2[1]*F2[3]
    for t in [2*F2[5]-B+3*A,3*B-11*A-4*(u**2-2*u-2)**2,49*A-9*B-4*(5*u**2+8*u+2)**2,9*A-B-4*(3*u**2+4*u+2)**2,27*A-7*B-4*(u-1)*(3*u+2)*(5*u+4)]:assert S.expand(t)==0
    for R,m,d,f in [(R1,1690,109850,[T,13*T-12,2*(21-13*T),2*(65*T-63),2*(63-13*T)]),(R2,162,8748,[T,2*(T-7),9*T-77,343-27*T,63-3*T])]:
        assert S.expand(prod(m*T-r for r in R)-d*d*prod(f))==0
    for x in [1,2,4,5,7,8]:assert -prod(int(t.subs(v,x))for t in F3)%9==6
    for y in [0,3,6]:assert -prod(H(S.Poly(t,v),1,y) for t in F3)%9==6
    for w in range(9):
        pair=sorted((9*w**4+s*12*w**3+22*w*w+s*4*w+1)%9 for s in (-1,1))
        assert sum(z%3==0 for z in pair)==int(w%3!=0)
        assert all(z for z in pair)
def primitive(p,m):
    for x in range(m): yield x,1
    for y in range(0,m,p):yield 1,y
def sieve(F,x,prime_powers,epis,ps,idxA,idxB,target):
    polys=[S.Poly(t,x)for t in F]
    support=[set() for _ in F]
    for i,j in combinations(range(len(F)),2):
        r=abs(int(S.resultant(F[i],F[j],x)));assert r
        for h in S.factorint(r):
            assert h in prime_powers
            support[i].add(h);support[j].add(h)
    def at(p,m):
        a=[tuple(map(int,q.all_coeffs()))for q in polys]
        for h,k in primitive(p,m):
            if k==1:yield h,k,tuple(sum(v*h**t for t,v in enumerate(f[::-1]))%m for f in a)
            else:yield h,k,tuple(sum(v*k**t for t,v in enumerate(f))%m for f in a)
    # For each prime, first retain just parity vectors. Then test global
    # candidates by d_i H_i square modulo p^e, allowing zeros throughout.
    possible=[];rows=[]
    for p,r in prime_powers.items():
        m=p**r;sq={t*t%m for t in range(m)}
        parity=[];patterns=set();data=set()
        for n in range(m):
            a=n;j=0
            while a and a%p==0:a//=p;j+=1
            parity.append([0,1] if n==0 else [j%2])
        for h,k,Fh in at(p,m):
            for a in product(*(parity[y] for y in Fh)):
                if sum(a)%2 or any(z and p not in support[i]for i,z in enumerate(a)):continue
                patterns.add(a);data.add(Fh)
        possible.append([tuple(p**v for v in z)for z in sorted(patterns)])
        rows.append((m,sq,data))
    passed=set()
    for a in product(*possible):
        for ss in epis:
            vec=tuple(prod(v) for v in zip(ss,*a))
            if all(any(all(d*y%m in sq for d,y in zip(vec,Fh))for Fh in data)for m,sq,data in rows):
                passed.add(vec)
    assert len(passed)==4
    sq={a*a%ps for a in range(ps)}
    for vec in sorted(passed):
        good=[(h,k,Fh)for h,k,Fh in at(ps,ps)if all(y*d%ps in sq for d,y in zip(vec,Fh))]
        assert len(good)==1
        h,k,Fh=good[0];A=prod(Fh[i]for i in idxA);B=prod(Fh[i]for i in idxB)
        a,b,t=target;assert A%ps and b%ps and (a*B-b*A*t)%ps==0
        print(" square classes",vec,"chart",(h,k),"tau",t,"mod",ps)
def cls(n,p):
    assert n
    if p==0:return int(n<0)
    a=0
    while n%p==0:n//=p;a^=1
    return a|((n%8)//2<<1) if p==2 else a|(int(pow(n,(p-1)//2,p)!=1)<<1)
def reduced(z,B):
    for t in B:z=min(z,z^t)
    return z
def basis(rows):
    b=[]
    for t in rows:
        r=reduced(t,b)
        if r:b=sorted(b+[r],reverse=True)
    return b
def descent(roots,places,pt):
    primes=sorted(S.factorint(abs(2*prod(b-a for a,b in combinations(roots,2)))))
    assert set(primes)==set(places)-{0}
    coords=[-1]+primes
    allcols=[0]*(4*len(coords))
    for p,(T,X) in places.items():
        dim=1 if p==0 else (3 if p==2 else 2)
        def mask(vec):
            assert cls(prod(vec),p)==0
            return sum(cls(c,p)<<(dim*j)for j,c in enumerate(vec[:4]))
        mat=[]
        for t in T:
            v=[roots[t]-r for r in roots]
            v[t]=prod(x for x in v if x);mat.append(mask(v))
        for x in X:mat.append(mask([x-r for r in roots]))
        b=basis(mat)
        assert len(b)=={0:2,2:6}.get(p,4)
        for i in range(len(allcols)):
            j,k=divmod(i,len(coords))
            r=reduced(cls(coords[k],p)<<(dim*j),b)
            allcols[i]=(allcols[i]<<(4*dim))+r
    assert len(allcols)-len(basis(allcols))==5
    print(' descent columns and constraint rank',len(allcols),len(basis(allcols)))
    from jet import log_direction
    a,b,c,v,w=log_direction(roots,*pt)
    print(' A,B modulo p^2',a,b,'contributions',c,'log/p',v,'unit',w)
def adverse():
    vals=[Q(164835,7970144),Q(161161,905760),Q(16354,1265),Q(1000960,47619),Q(2112956928,16942050125)]
    a,b,c,d,f=vals
    assert a*b*c*d==1 and len(set(vals))==5 and min(vals)>0
    assert (2*a*b*c+a+b+c-d)**2==4*(a*b+1)*(a*c+1)*(b*c+1)*(d*f+1)
    for x,y in combinations(vals,2):
        for v in (x*y,x*y+1):
            sqrt(v.numerator);sqrt(v.denominator)
    print(' positive example outside the three parameter images verified')
if __name__=='__main__':
    algebra()
    sieve(F1,v,{2:13,3:8,5:5,7:4,13:3},[(1,1,1,1,s,-s)for s in (-1,1)],11,[0,1],[2],(21,13,1))
    sieve(F2,u,{2:12,3:8,7:5},[(1,1,1,1,s,1,s)for s in (-1,1)],17,[0,2],[1,3],(7,3,9))
    t=([0,1,2,3],[])
    descent(R1,{0:([0,2],[]),2:(t[0],[3,1562]),3:t,5:t,7:([0,1,2],[28]),13:t,17:([0,1,2],[2])},(1690,8788000,11,14))
    descent(R2,{0:([0,2],[]),2:(t[0],[5,1138]),3:t,7:t,11:([0,1,3],[6])},(1458,6298560,17,10))
    adverse()
    boundary()
    print("All checks passed.")
