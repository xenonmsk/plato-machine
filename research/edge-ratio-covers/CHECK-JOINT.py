#!/usr/bin/env python3
"""Independent fixed-frame arithmetic audit. Uses explicit local spans and
incremental constraint-kernel pullbacks of the current basis; no global matrix
row construction, no dual annihilator. Exact normalized public frame input."""
import sys,json,hashlib,collections,itertools
from fractions import Fraction as F
from math import isqrt,prod,gcd,lcm
from functools import lru_cache
import sympy
C=itertools.combinations
ED=tuple(C(range(5),2))
IX={e:i for i,e in enumerate(ED)}
def idx(i,j):return IX[tuple(sorted((i,j)))]
def root(x):
    x=F(x)
    if x<0:return None
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    return F(a,b) if a*a==x.numerator and b*b==x.denominator else None
def square(x):return root(x) is not None
def mkframes(data):
    out=[(tuple(map(F,d["rows"])),tuple(map(F,d["columns"]))) for d in data]
    assert len(out)==519 and len(set(out))==519
    assert all(len(a)==4 and len(b)==5 and a[0]==0 and b[0]==1 and all(root(x+y)>0 for x in a for y in b) for a,b in out)
    assert out==sorted(out)
    return out
@lru_cache(None)
def prime_certificate(p):
    p=int(p)
    if p==2:return 1
    f={int(q):int(e) for q,e in sympy.factorint(p-1).items()}
    assert prod(q**e for q,e in f.items())==p-1
    assert all(prime_certificate(q) for q in f)
    for a in range(2,p):
        if pow(a,p-1,p)==1 and all(gcd(pow(a,(p-1)//q,p)-1,p)==1 for q in f):
            return a
    raise ValueError(p)
@lru_cache(None)
def primebases(n):
    n=abs(int(n));assert n
    f={int(q):int(e) for q,e in sympy.factorint(n).items()}
    assert prod(q**e for q,e in f.items())==n
    assert all(prime_certificate(q) for q in f)
    return frozenset(f)
@lru_cache(maxsize=100000)
def unitclass(x,p):
    x=F(x);assert x
    a,b=x.numerator,x.denominator;t=0
    while a%p==0:a//=p;t^=1
    while b%p==0:b//=p;t^=1
    if p==2:
        u=(a*pow(b,-1,8))%8
        # independent squareclass coordinates: bit1=5, bit2=-1, bit0=valuation
        return t^((u in (3,5))<<1)^((u in (3,7))<<2)
    u=a*pow(b,-1,p)%p
    return t^((pow(u,(p-1)//2,p)==p-1)<<1)
def pack(seq,p):
    shift=3 if p==2 else 2
    return sum(unitclass(x,p)<<(i*shift) for i,x in enumerate(seq))
def parity(x):return x.bit_count()&1
def xor(seq):
    w=0
    for v in seq:w^=v
    return w
def explicit_span(vecs):
    s={0}
    for v in vecs:s|={x^v for x in s}
    return s
def torsion(roots):
    return [tuple(roots[i]-r if i!=j else prod(roots[i]-z for k,z in enumerate(roots) if i!=k) for j,r in enumerate(roots)) for i in range(len(roots)-1)]
def restrict_live(live,images,span):
    # For each live basis vector, compute its coset representative by direct span minimum.
    # This map is linear over F2 (zeroing pivot bits gives lexicographic minimum).
    imap={};out=[]
    for v in live:
        y=xor(images[i] for i in range(len(images)) if v>>i&1)
        y=min(y^s for s in span)
        while y:
            p=y.bit_length()-1
            if p not in imap:
                imap[p]=(y,v);break
            old,w=imap[p];y^=old;v^=w
        if not y:out.append(v)
    return out
def local_oracle(b,p):
    tab={i*i%p for i in range(1,p)}
    def leg(z):
        z%=p;assert z
        return int(z not in tab)
    def sig(v):
        return sum((v[k]^v[0])<<k for k in range(1,10))
    rb=[b0%p for b0 in b];assert len(set(rb))==5
    admissible=set()
    # Enumerate signed roots of all residues, choose first nonzero root modulo simultaneous signs.
    rdict={}
    for x in range(p):rdict.setdefault(x*x%p,[]).append(x)
    for a in range(p):
        pools=[rdict.get((a+c)%p,[]) for c in rb]
        if not all(pools):continue
        for v in itertools.product(*pools):
            u=next(x for x in v if x)
            if u>p-u:continue
            base=(v[0]+v[1])%p;assert base
            adm=[leg((v[i]+v[j])*pow(base,-1,p)) for i,j in ED]
            admissible.add(sum(t<<k for k,t in enumerate(adm) if k))
    # infinity exact normalized leading unit formula; independent residue
    # expansion check at both t^-1 = p and p^2 on every sign class.
    for sign in itertools.product((-1,1),repeat=4):
        eps=(1,)+sign
        direct=[leg(eps[i] if eps[i]==eps[j] else eps[i]*(rb[i]-rb[j])) for i,j in ED]
        ds=sig(direct)
        for h in (1,2):
            zmod=p**(2*h+1)
            vals=[]
            for i,j in ED:
                vi=eps[i]*(1+(pow(2,-1,p)*rb[i]%p)*p**(2*h))
                vj=eps[j]*(1+(pow(2,-1,p)*rb[j]%p)*p**(2*h))
                z=(vi+vj)%zmod
                assert z
                while z%p==0:z//=p
                vals.append(leg(z))
            assert sig(vals)==ds
        admissible.add(ds)
    return admissible
RANK4={2,42,46,48,54,56,67,84,127,144,166,173,192,194,198,215,225,247,261,263,269,292,293,299,309,334,335,343,350,382,401,414,429,442,444,495,498,513,515,516}
def compute(FR):
    hist=[collections.Counter() for _ in range(4)]
    cert=[];full=omit=0;fr4full=fr4omit=0;rejections=0;maximum=0
    collision=collections.Counter();gap_collision=0;zeros=0
    first_collision=None;all_q_gamma=0;curve_identity=0
    for id,(A,B) in enumerate(FR):
        rs=[root(b) for b in B];assert all(rs)
        D=lcm(*(q.denominator for q in rs));rr=[int(q*D) for q in rs]
        G=gcd(*rr);rr=[q//G for q in rr];scale=F(D,G)**2
        b=[r*r for r in rr];qa=[[root((a+B[j])*scale) for j in range(5)] for a in A]
        assert all(q is not None and q>0 for row in qa for q in row)
        # Exact ten differences; direct product factorization, certify recursively.
        gaps=[b[j]-b[i] for i,j in ED]
        gb=[primebases(rr[j]-rr[i])|primebases(rr[j]+rr[i]) for i,j in ED]
        S=sorted(set().union({2},*gb));gg={p:next((e for e in range(10) if p not in gb[e]),0) for p in S}
        vs=[(p,e) for p in S for e in range(10) if p in gb[e] and e!=gg[p]]
        inds={x:i for i,x in enumerate(vs)};n=len(vs)
        def signature(s):
            v=0
            for j,(p,e) in enumerate(vs):
                if unitclass(F(s[e],s[gg[p]]),p)&1:v|=1<<j
            for e in range(10):
                value=F(s[e],s[0])
                for p in S:
                    pe=inds.get((p,e));p0=inds.get((p,0))
                    bit=(0 if pe is None else v>>pe&1)^(0 if p0 is None else v>>p0&1)
                    if bit:value/=p
                assert square(value),(id,e,value)
            return v
        sums=[[q[i]+q[j] for i,j in ED] for q in qa]
        sources=[signature(q) for q in sums]
        flips=[]
        for q in qa:
            ff=[-q[0],*q[1:]]
            sf=[ff[i]+ff[j] for i,j in ED]
            assert min(sf)>0
            flips.append(signature(sf))
        gamma=sources[0]^flips[0]
        assert all(x^y==gamma for x,y in zip(sources,flips))
        cs=[gaps[e] if i==0 else 1 for e,(i,j) in enumerate(ED)]
        assert signature(cs)==gamma
        assert len(explicit_span([*sources,gamma]))==32
        # Iterate all 16 actual curve factors; explicit local source spans.
        live=[1<<i for i in range(n)]
        stages=[n];qfull=qomit=0
        maps=[]
        for K in (5,3):
            for I in C(range(5),K):
                masks=[frozenset(idx(j,k) for k in I if k!=j) for j in I]
                E=[-b[j] for j in I];maps.append((K//2,E,masks))
        for i,j,k,l in C(range(5),4):
            c=(b[j]-b[i])*(b[l]-b[k]);d=(b[k]-b[i])*(b[l]-b[j]);assert 0<c<d
            p1={idx(i,j),idx(k,l)};p2={idx(i,k),idx(j,l)};p3={idx(i,l),idx(j,k)}
            masks=[p1^p2,p1^p3,p2^p3];maps.append((1,[0,-c,-d],masks))
            for q in qa:
                s=[q[u]+q[v] for u,v in ED]
                A0=prod(s[e] for e in p1);B0=prod(s[e] for e in p2);C0=prod(s[e] for e in p3)
                U=A0*B0
                assert A0*C0==U+c and B0*C0==U+d and (A0*B0*C0)**2==U*(U+c)*(U+d)
                curve_identity+=1
        for kk,(g,E,masks) in enumerate(maps):
            actual=[tuple(prod(s[e] for e in m) for m in masks) for s in sums]
            tors=torsion(E)
            for p in S:
                z=3 if p==2 else 2
                loc=explicit_span(pack(v,p) for v in actual+tors)
                expected=1<<(g*(3 if p==2 else 2));assert len(loc)<=expected,(id,kk,p,len(loc),expected)
                if len(loc)<expected:qomit+=1;continue
                qfull+=1
                images=[]
                for P,e in vs:
                    h=unitclass(P,p)
                    images.append(xor(h<<(z*j) for j,m in enumerate(masks) if e in m))
                live=restrict_live(live,images,loc)
                for s in (*sources,gamma):
                    assert xor(images[i] for i in range(n) if s>>i&1) in loc
            if kk in (0,10,15):stages.append(len(live))
        assert stages[2:]==[5,5],(id,stages)
        for h,v in zip(hist,stages):h[v]+=1
        cand=explicit_span(live)
        assert cand==explicit_span([*sources,gamma]) and len(cand)==32
        known={0,gamma,*sources,*[s^gamma for s in sources]}
        assert len(known)==10
        rejected={}
        for p in sympy.primerange(3,500):
            p=int(p)
            if p in gg:continue
            loc=local_oracle(b,p)
            coeff=[((1<<e) if e else 1022) if pow(P%p,(p-1)//2,p)==p-1 else 0 for P,e in vs]
            def lm(s):return xor(coeff[i] for i in range(n) if s>>i&1)
            assert all(lm(s) in loc for s in known)
            for s in cand-known:
                if lm(s) not in loc:rejected[s]=p
            cand-=set(rejected)
            if cand==known:break
        assert cand==known and len(rejected)==22
        rejections+=len(rejected);maximum=max(maximum,max(rejected.values()))
        full+=qfull;omit+=qomit
        if id in RANK4:fr4full+=qfull;fr4omit+=qomit
        cert.append((id,vs,sorted(cand),sorted(rejected.items()),sources,gamma))
        # gamma in positive genus2 Kummer must be torsion at largest branch;
        # direct signed flip of each old mark; same even-product class.
        E=[-b[j] for j in range(5)]
        T=torsion(E)[0]
        for q,s in zip(qa,sums):
            z=[-q[0],*q[1:]];sf=[z[i]+z[j] for i,j in ED]
            for j in range(5):
                c=prod(F(sf[idx(j,k)],s[idx(j,k)]) for k in range(5) if k!=j)
                assert square(c/F(T[j])),(id,j,c,T[j])
                all_q_gamma+=1
        # collision adverse, independently direct exact ratio quotient.
        for K in (3,4,5):
            for I in C(range(5),K):
                ix=[idx(i,j) for i,j in C(I,2)]
                for ii,jj in C(range(4),2):
                    if all(square(sums[ii][k]*sums[jj][ix[0]]/(sums[jj][k]*sums[ii][ix[0]])) for k in ix[1:]):
                        collision[K]+=1
                        if first_collision is None:first_collision=(id,I,ii,jj)
        gap_collision+=sum(square(F(gaps[i],gaps[j])) for i,j in C(range(10),2))
        zeros+=not all(square(B[j]-B[0]) for j in range(1,5))
        if id%50==0:print("progress",id,flush=True,file=sys.stderr)
    return dict(frames=len(FR),dim_hist=[sorted(h.items()) for h in hist],full=full,omitted=omit,certified_primes=prime_certificate.cache_info().currsize,rank4_full=fr4full,rank4_omit=fr4omit,excluded=rejections,maxp=maximum,certificate_digest=hashlib.sha256(json.dumps(cert,separators=(',',':')).encode()).hexdigest(),collisions=dict(collision),first_collision=first_collision,gap_collision=gap_collision,zeros=zeros,quartic_identities=curve_identity,positive_quintic_gamma_coords=all_q_gamma)
if __name__=="__main__":
    data=json.load(sys.stdin)
    print(json.dumps(compute(mkframes(data)),sort_keys=True))
