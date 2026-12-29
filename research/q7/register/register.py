"""Proof certificate and exact event register. Python 3.10+, no third-party packages."""
from pathlib import Path
from fractions import Fraction as Q
import csv
import sys
N=2**52
D=Q(1,2**120)
ROOT=Path(__file__).resolve().parent

def check(c):
    if not c:
        raise ArithmeticError("rational certificate failed")

def atan(q):
    a=sum(Q((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(168))
    return a,a+Q(1,337*q**337)

a,b=atan(5)
c,d=atan(239)
L,H=16*a-4*d,16*b-4*c
P=(L+H)/2
C=1-11*D**3/32
check(3<L<H<4 and H-L<Q(1,2**700))
check(Q(157,100)<L*C/2<H/2<Q(158,100))
check(1<11*L/32<11*H/32<Q(109,100))
check(2**12*N**2*D**2/(2*N-1)<Q(1,2**175))

def sharp():
    j=4606392956247665
    m=int(j*P*2**257)
    q=Q(m,2**257*j)
    check(m%2==1 and 2**310<m<2**311 and j%2==1 and j<2*N)
    check((1-11*D**3/32)*H+Q(1,2**500)<q<(1-11*D**3/256)*L-Q(1,2**500))
    check(2**12*N**2*D**5/(2*N-1)<Q(1,2**500))
    print("310-bit nearest and 311-bit directed obstruction passed")

def bounds(p,e):
    scale=2**(p-e-2)
    n=min(2*N-1,int(8*Q(2)**e/(L-Q(1,2**350))))
    K=(n+1)//2
    check(1<=K<=N)
    if p==309:
        return n,scale*(L-Q(11,10)*D**3),scale*H
    check(p==484)
    error=2**12*K**2*D**5/(2*K-1)
    return n,scale*(C*L-error),scale*(C*H+error)

def neighbours(x,n):
    # Generator only. The verifier below does not rely on this search.
    a,b,c,d=0,1,1,0
    while b+d<=n:
        u=x.numerator*b-x.denominator*a
        v=x.denominator*c-x.numerator*d
        check(u>0 and v>0)
        if u>v:
            r=(u-1)//v
            if d:r=min(r,(n-b)//d)
            a,b=a+r*c,b+r*d
        else:
            r=min((v-1)//u,(n-d)//b)
            c,d=c+r*a,d+r*b
        check(r>0)
    return a,b,c,d

def build():
    with (ROOT/"cells.csv").open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(["p","e","n","a","b","c","d"])
        for p in (309,484):
            for e in range(-1,53):
                n,l,r=bounds(p,e)
                w.writerow([p,e,n,*neighbours((l+r)/2,n)])

def verify(rows):
    check(len(rows)==108)
    for i,(p,e,n,a,b,c,d) in enumerate(rows):
        check((p,e)==((309,484)[i//54],i%54-1))
        Nmax,l,r=bounds(p,e)
        check(n==Nmax and 0<b<=n and 0<d<=n and b+d>n)
        check(b*c-a*d==1 and Q(a,b)<l<r<Q(c,d))

def exponent(x):
    e=x.numerator.bit_length()-x.denominator.bit_length()
    return e-int(Q(2)**e>x)

def rnd(t,p,mode):
    step=Q(2)**(exponent(t)-p+1)
    m,r=divmod(t,step)
    check(r>0 and (mode!="near" or 2*r!=step))
    return (m+int(mode=="up" or (mode=="near" and 2*r>step)))*step

def stamp(k,p,mode="near",exact_scale=False):
    if not (isinstance(k,int) and 1<=k<=N and isinstance(p,int) and 2<=p<=(484 if exact_scale else 309)+int(mode!="near")
            and mode in ("down","near","up")):
        raise ValueError("outside the certified domain")
    return rnd((2*k-1)*(C if exact_scale else 1)*P/4,p,mode)

def count(p,mode="near",limit=N,exact_scale=False):
    z=stamp(limit,p,mode,exact_scale)
    B=2**p
    if z<B or (mode!="down" and z==B):return limit
    e=exponent(z)
    j=lambda b:min(limit,int(2*b/((C if exact_scale else 1)*P)+Q(1,2)))
    rank=(e-p)*2**(p-1)+(z-2**e)/Q(2)**(e-p+1)
    check(rank.denominator==1)
    return j(B+(mode=="near"))+(mode=="down")+int(rank)

def main():
    if sys.argv[1:]==["--generate"]:build()
    with (ROOT/"cells.csv").open(newline="") as f:
        rows=list(csv.reader(f))
    check(rows.pop(0)==["p","e","n","a","b","c","d"])
    cells=[tuple(map(int,r)) for r in rows]
    verify(cells)
    sharp()
    print("108 exact Farey certificates passed")
    for i in (0,51,53,54,106,107):
        bad=cells.copy()
        bad[i]=bad[i][:-1]+(bad[i][-1]+1,)
        try:verify(bad)
        except ArithmeticError:continue
        raise ArithmeticError("bad certificate accepted")
    print("6 altered endpoint pairs rejected")
    for p in range(2,54):
        for m in ("down","near","up"):
            check((count(p,m)==N)==(p==53))
            check(count(p,m)==count(p,m,exact_scale=True))
    for p in range(2,11):
        for m in ("down","near","up"):
            seen=set()
            for k in range(1,2049):
                seen.add(stamp(k,p,m))
                check(len(seen)==count(p,m,k))
    print("55296 prefix counts checked by enumeration")
    print("precision    down                 nearest              up")
    for p in (2,8,11,24,52,53,113,309,484):
        print(f"{p:9d}",*(f"{count(p,m,exact_scale=p>309):20d}" for m in ("down","near","up")))

if __name__=="__main__":
    main()
