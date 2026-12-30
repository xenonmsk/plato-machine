"""Two closed cutoffs for the selected representatives. Arithmetic only."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from math import gcd,isqrt
from fractions import Fraction as Q
from arith import root3,atan
if not __debug__: raise ValueError('enable assertions')
S=10**24
P=3141592653589793238462643
x,y=atan(5);z,w=atan(239)
assert Q(P,S)<16*x-4*w<16*y-4*z<Q(P+1,S)
assert 6366*(P+1)<20000*S<6367*P
assert Q(P+1,S)<Q(355,113)
def test():
    A=[]
    both={}
    undec=[]
    for p in range(256,6367):
        for n in range(1,p//256+1):
            if gcd(p,n)!=1:continue
            l=root3(2*n*n*S**3//(3*p*p));h=l+1
            D=60*S**5
            L=D+120*l*S**4+5*l**3*S*S-126*h**5
            H=D+120*h*S**4+5*h**3*S*S+126*h**5
            if (p*P)**2*L**3>(20000*S)**2*D**3:continue
            for k in [n,-n]:
                m=p-k
                b=8*m*(4*m*m-p*p)
                a=3*m*(4*m*m-p*p)+6*p*p*(p+m)
                mn=12*l**3*(5*a*S*S-14*h*h*b)
                mx=12*h**3*(5*a*S*S+14*h*h*b)
                if mn*1000001>H*b:continue
                if mx*1000001>L*b or (p*(P+1))**2*H**3>(20000*S)**2*D**3:
                    undec.append((p,k));continue
                A.append((p,k))
                both[p,n]=(isqrt((p*P)**2*L**3//(4*D**3)),1+isqrt((p*(P+1))**2*H**3//(4*D**3)))
    return A,both,undec
if __name__=='__main__':
    from endpoint import check
    from majorants import bounds,test as uniform,applications
    uniform()
    applications()
    A,B,U=test()
    assert len(A)==31139 and len(U)==12
    cases=['p,n,k_lo_times_10^18,k_hi_times_10^18,accepted']
    print('Certain signed',len(A),'uncertain signed',len(U))
    for p,n in U:
        x,y=check(p,n,root3)
        print(p,n,'k x10^18',int(10**18*x),1+int(10**18*y))
        take=y<=Q(1,10**6)
        assert take or x>Q(1,10**6)
        lo,hi=int(10**18*x),1+int(10**18*y)
        assert hi<=10**12 if take else lo>10**12
        cases.append(f'{p},{n},{lo},{hi},{int(take)}')
        if take:
            D=60*S**5
            l=root3(2*n*n*S**3//(3*p*p));h=l+1
            L=D+120*l*S**4+5*l**3*S*S-126*h**5
            H=D+120*h*S**4+5*h**3*S*S+126*h**5
            assert (p*(P+1))**2*H**3<=(20000*S)**2*D**3
            B[p,abs(n)]=(isqrt((p*P)**2*L**3//(4*D**3)),1+isqrt((p*(P+1))**2*H**3//(4*D**3)))
            A.append((p,n))
    print('Included signed',len(A),sum(n>0 for p,n in A),sum(n<0 for p,n in A))
    c=sorted((v,k) for k,v in B.items())
    g=min((y[0][0]-x[0][1],x,y) for x,y in zip(c,c[1:]))
    print('Minimum external gap x10^24',g)
    assert len(A)==len(set(A))==31144 and len(B)==15592
    assert sum(k>0 for p,k in A)==15552 and g[0]>19*10**19
    assert Q(P,S)*4/(22500*6366**4)>Q(3,10**19)
    # Exclude all remaining slopes. For negative slopes in B use a>=1.

    for d,J in [(Q('.19'),Q('2.1')),(Q('.27'),Q(9))]:
        assert 1+2*d+d**3/12+J*d**5<Q('1.6')
    assert Q(2,3)*(Q(3,8)-Q('2.8')*Q('.19')**2)/Q('1.6')/256**2>Q(1,10**6)
    def amp(r):
        a=1-r
        return Q(3,8)+3*(1+1/a)/(4*(4*a*a-1))
    assert amp(Q('.1'))-12*d*d>Q('.14')
    row=bounds(d,Q(1,6),Q('2.4'),Q('.15'))
    e=row[4]
    u=Q('2.4')*d**3; w=Q('.15')*d**2; z=d*(1+u)/2
    E=((1-w-z)**(-2)+(1-w+z)**(-2))/2-1-2*w
    B=((1-w-z)**(-1)+(1-w+z)**(-1))/2-1-w-d*d/4
    assert e*Q(2,3)+(u*u/(1-u)+2*d*(B+Q(3,10)*Q(3,2)*d**3*E))/d**3<Q('.55')
    assert amp(-Q(1,6))>Q('.688') and Q(2,3)*Q('.138')/160>Q(1,10**6)
    print('Both caps decided over A and B. 31,144 periods with gap > 3e-19.')

    from collections import Counter
    present=set(A)
    borderline=set(U)
    assert len(present & borderline)==5
    lines=['p,n,q,block,T_lo_times_10^24,T_hi_times_10^24,decision']
    for j,((lo,hi),(p,h)) in enumerate(c,1):
        assert 0<lo<=hi<10000*S
        for n in (h,-h):
            if (p,n) in present:
                decision='residual' if (p,n) in borderline else 'bound'
                lines.append(f'{p},{n},{p-n},{j},{lo},{hi},{decision}')
    assert len(lines)==31145
    counts=Counter(p-n for p,n in A)
    assert len(counts)==5563 and max(counts.values())==16
    assert sum(v==16 for v in counts.values())==28
    assert {n for p,n in A if p-n==6049}=={s*j for s in (-1,1) for j in range(1,9)}
    print('Complete cyclic words',len(counts),'with multiplicity 16:',sum(v==16 for v in counts.values()))
    print('Largest count per full word',max(counts.values()),
          'least q attaining it', min(k for k in counts if counts[k]==16))
    if len(sys.argv)>2:
        raise SystemExit('usage: census.py [new-output-directory]')
    dest=Path(__file__).resolve().parent.parent/'data'
    if len(sys.argv)==2:
        dest=Path(sys.argv[1])
        dest.mkdir(exist_ok=False)
    for name,rows in [('periods.csv',lines),('boundary.csv',cases)]:
        raw=('\n'.join(rows)+'\n').encode('ascii')
        if len(sys.argv)==2:
            (dest/name).write_bytes(raw)
        else:
            assert (dest/name).read_bytes()==raw,name+' differs'
