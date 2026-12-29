"""Finite controls for ExceptionalPins.tex. Python 3.10+, standard library only.

Use python3 -IB checks.py. No input or external state. Small artificial prime
cutoffs test the exact allocation argument. They do not approximate asymptotic
constants. The final tests use floating-point arithmetic to detect sign errors.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, erfc, exp, expm1, gcd, log, pi, prod, sqrt
from statistics import NormalDist
import sys

assert __debug__ and sys.flags.isolated

forms = [(1,0,1),(2,1,3),(5,2,3),(7,1,2),(3,1,6),(5,1,10),(1,-7,50)]
zero = (0,0,0)
def norm(G, u):
    A,B,C = G
    x,y = u
    return A*x*x + 2*B*x*y + C*y*y

def split_lines():
    tests = exceptional = nonunit = 0
    for G in forms:
        A,B,C = G
        D = A*C-B*B
        for p in (3,5,7,11,13,17,19,23,29):
            if D%p == 0 or pow(-D,(p-1)//2,p) != 1:
                continue
            H = [(x,y) for x,y in product(range(p), repeat=2)
                 if norm(G,(x,y))%p == 0]
            assert len(H) == 2*p-1
            joint = Counter(((u-x)%p,(v-y)%p) for (u,v),(x,y) in product(H,repeat=2))
            for d in product(range(p),repeat=2):
                n = joint[d]
                assert n == (2*p-1 if d==(0,0) else p if norm(G,d)%p==0 else 2)
                if d != (0,0) and norm(G,d)%p==0:
                    # Reject both the generic intersection count and artificial independence.
                    assert n != 2 and n*p*p != len(H)**2
                    exceptional += 1
                nonunit += A%p == 0
                tests += 1
    assert nonunit and exceptional
    print('split-line displacements, one shared line, leading coefficient nonunit',
          tests, exceptional, nonunit)

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

@lru_cache(None)
def delta(steps,x):
    if not steps:
        return int(min(x)>0)
    return delta(steps[:-1],add(x,steps[-1]))-delta(steps[:-1],x)

def truncation():
    dirs = list(product((0,1), repeat=3))[1:]
    tested = failures_without_remainder = 0
    for K,V in product(range(2),range(4)):
        for early in combinations_with_replacement(dirs,K):
            for now in combinations_with_replacement(dirs,V):
                shift = tuple(map(sum,zip(*now))) if now else zero
                polys = [[early+sub for sub in combinations(now,a)] for a in range(V+1)]
                for x in product((-5,-3,-1,0,1),repeat=3):
                    exact = delta(early,add(x,shift))
                    crossing = sum(t<=0<t+K+V for t in x)
                    partial = 0
                    for cap,poly in enumerate(polys):
                        partial += sum(delta(q,x) for q in poly)
                        gap = abs(exact-partial)
                        assert gap <= crossing*2**(K+1)*3**(cap+1)*comb(V,cap+1)
                        failures_without_remainder += gap!=0
                        tested += 1
                    assert exact == partial
    assert failures_without_remainder
    print('three-coordinate truncation tests, nonzero remainders',
          tested, failures_without_remainder)

@lru_cache(None)
def factor(n):
    assert n>0
    out = []
    p = 2
    while p*p <= n:
        if n%p==0:
            e = 0
            while n%p==0:
                e += 1
                n //= p
            out.append((p,e))
        p += 1 if p==2 else 2
    if n>1:
        out.append((n,1))
    return tuple(out)

@lru_cache(None)
def root(D,p,e):
    # Choose the least positive root at p and lift it uniquely to p**e.
    # Use exhaustive search only for the tiny primes in this check.
    if e==1:
        if p%4==3:
            r=pow(-D,(p+1)//4,p)
        else:
            r=next(x for x in range(1,p) if (x*x+D)%p==0)
        r=min(r,p-r)
    else:
        r=root(D,p,e-1)
        m=p**(e-1)
        r+=m*((-((r*r+D)//m)*pow(2*r,-1,p))%p)
    assert (r*r+D)%p**e==0
    return r

def order(a,p,e):
    j=0
    while j<e and a%p==0:
        a//=p
        j+=1
    return j

def split_order(G,v,p,e):
    A,B,C=G
    x,y=v
    D=A*C-B*B
    if A%p==0:
        if C%p:
            A,C,x,y=C,A,y,x
        else:
            A,B,y=A+2*B+C,B+C,y-x
    assert A%p
    r=root(D,p,e)
    j=order(A*x+(B+r)*y,p,e)
    k=order(A*x+(B-r)*y,p,e)
    assert j+k==e
    return j

def compare(G,v,u):
    A,B,C=G
    x,y=v
    a,b=u
    cosine=Fraction(A*x*a+B*(x*b+y*a)+C*y*b,norm(G,v))
    t=Fraction(x*b-y*a,norm(G,v))
    assert cosine*cosine+(A*C-B*B)*t*t==1
    return cosine.denominator,t!=0

def adaptive_allocations():
    cutoffs=(113,43,13,3)
    limit=25
    levels=Counter()
    pairs=labels=spoiled=0
    false_pairs=0
    for G in forms:
        A,B,C=G
        D=A*C-B*B
        for i,j,q in [(0,0,1),(27,25,2),(32,29,3),(40,52,5)]:
            assert gcd(i,j,q)==1
            E=gcd(A*q*q,2*B*q*q,C*q*q,2*q*(A*i+B*j),2*q*(B*i+C*j),norm(G,(i,j)))
            assert (2*q*q)%E==0
            fibres=defaultdict(list)
            for x,y in product(range(1,28),range(1,26)):
                v=i-q*x,j-q*y
                f=norm(G,v)
                assert f%E==0
                if f:
                    fibres[f//E].append(((x,y),v))
            bad_by_W=Counter()
            spoiled_by_W=Counter()
            for f,pts in fibres.items():
                labels+=1
                # All singletons pass the allocation test without a square root.
                good=[(p,e) for p,e in factor(f) if (2*D*q)%p]
                split=[(p,e) for p,e in good if pow(-D,(p-1)//2,p)==1]
                F=[f//prod(p**e for p,e in good if p>X) for X in cutoffs]
                assert all(a>=b for a,b in zip(F,F[1:]))
                W=sum(p>cutoffs[0] for p,e in split)
                chosen=next((a for a,v in enumerate(F) if v<=limit),None)
                levels[chosen]+=1
                affected=set()
                data={}
                for (x,v),(y,u) in combinations(pts,2):
                    b,turn=compare(G,v,u)
                    data[x,y]=b
                    if turn and b<=4*limit:
                        affected.update((x,y))
                exceptional=len(pts) if chosen is None else len(affected)
                damage=2*exceptional>len(pts)
                bad_by_W[W]+=exceptional
                if damage:
                    spoiled+=1
                    spoiled_by_W[W]+=len(pts)
                for a,X in enumerate(cutoffs):
                    available=prod(e+1 for p,e in split if p>X)
                    if a==chosen and not damage:
                        assert len(pts)<=4*available
                    if a==0:
                        assert len(pts)<=18*F[a]**2*available
                    if len(pts)<=1:
                        continue
                    codes={x:tuple(split_order(G,v,p,e) for p,e in split if p>X)
                           for x,v in pts}
                    assert len(set(codes.values()))<=available
                    for (x,y),b in data.items():
                        diff=(x[0]-y[0],x[1]-y[1])
                        if codes[x]==codes[y]:
                            assert norm(G,diff)%(f//F[a])==0
                            assert (4*F[a])%b==0
                            pairs+=1
                        elif (4*F[a])%b:
                            false_pairs+=1
                if not damage:
                    assert chosen is not None
            assert all(v<=2*bad_by_W[w] for w,v in spoiled_by_W.items())
    assert all(levels[i] for i in range(4)) and levels[None] and false_pairs
    print('lengths, same-allocation comparisons, spoiled lengths, false across allocations',
          labels,pairs,spoiled,false_pairs)
    print('first passing cutoff 0,1,2,3,none',*[levels[j] for j in (0,1,2,3,None)])

def finite_budgets():
    pts=list(product(range(1,4),repeat=2))
    pins=[(0,0),(2,0),(4,0)]
    costs=defaultdict(list)
    for bits in range(1<<len(pts)):
        chosen=[p for j,p in enumerate(pts) if bits>>j&1]
        c=tuple(len({(x-a)**2+(y-b)**2 for x,y in chosen}) for a,b in pins)
        costs[len(chosen)].append(c)
    tests=separate=0
    for weights in product((1,2,5),repeat=3):
        val={k:[max(Fraction(x,w) for x,w in zip(c,weights)) for c in cs]
             for k,cs in costs.items()}
        for k in range(1,10):
            m=min(val[k])
            assert max(s for s,arr in val.items() if min(arr)<=m)>=k
            assert max(s for s,arr in val.items() if min(arr)<m)<k
            independent=max(Fraction(min(c[i] for c in costs[k]),w)
                            for i,w in enumerate(weights))
            assert independent<=m
            separate+=independent<m
            tests+=1
    assert separate
    print('exact weighted budget inversions, separate-optimum failures',tests,separate)

def tail(x):
    return erfc(x/sqrt(2))/2

def root_in_interval(f,alpha,a,b):
    assert f(a)>=alpha-1e-11 and f(b)<=alpha+1e-11
    for _ in range(70):
        m=(a+b)/2
        if f(m)>alpha:
            a=m
        else:
            b=m
    m=(a+b)/2
    assert abs(f(m)-alpha)<1e-10
    return m

def numerical_signs():
    inv=NormalDist().inv_cdf
    count=weights=0
    for k,alpha in product(range(1,5),(.01,.25,.41,.75,.99)):
        r=-inv(alpha**(1/k))
        r1=-inv(alpha)
        for ts in combinations_with_replacement((64,80,100,1000,10**6),k):
            T=ts[0]
            bar=sum(ts)/k
            def f(h):
                return prod(tail((h-t)/sqrt(t)) for t in ts)
            h=root_in_interval(f,alpha,T+r*sqrt(T),T+r1*sqrt(T))
            assert h<=bar+r*sqrt(bar)+1e-10
            count+=1
        for shifts in combinations_with_replacement((0,.1,.9,4,1000),k-1):
            def f(u):
                return prod(tail(u-x) for x in (0,)+shifts)
            u=root_in_interval(f,alpha,r,r1)
            assert f(u+.001)<alpha<f(u-.001)
            weights+=1
    print('Gaussian quantile and Jensen comparisons, weight roots',count,weights)
    for L in (1,3,7):
        errors=[]
        for ell in (1e6,1e12,1e18,1e24):
            x=-inv(L/sqrt(ell))
            phi=exp(-x*x/2)/sqrt(2*pi)
            assert phi*x/(x*x+1)<L/sqrt(ell)<phi/x
            errors.append(x*x-log(ell)+log(log(ell))+2*log(L)+log(2*pi))
        assert all(b<a for a,b in zip(errors,errors[1:])) and errors[-1]>0
        print('Mills expansion remainder at L =',L,*(f'{e:.5f}' for e in errors))
    # The growing-slack regime. First calibrate the exact Gaussian product,
    # then compare its next asymptotic constant with (21a).
    trials=0
    for k,m,alpha in product((1,2,5),(1,3,8),(.05,.25,.7)):
        r=-inv(alpha**(1/k))
        c=k*exp(-r*r/2)/(sqrt(2*pi)*m*tail(r))
        for R in (1.e3,1.e5,1.e7,1.e9):
            P=tail(r-1/R)**k
            deficit=-expm1(log(alpha/P)/m)
            x=-inv(deficit)
            assert abs(P*tail(-x)**m-alpha)<1.e-11
            assert abs(deficit*R/c-1)<0.02
            residual=x*x-2*log(R)+log(log(R))+log(4*pi*c*c)
            assert abs(residual)<(1.8 if R<1.e9 else .3)
            trials+=1
    print('growing-slack Gaussian calibrations',trials)
    # At the exact boundary the cardinality is unchanged when a moving density crosses it.
    n=1024
    alpha=Fraction(1,4)+Fraction(1,2*n)
    assert int(n*alpha)==n//4 and Fraction(1,4)<alpha<Fraction(1,2)
    print('nonuniform exceptional count onset control passed')

if __name__=="__main__":
    split_lines()
    truncation()
    adaptive_allocations()
    finite_budgets()
    numerical_signs()
