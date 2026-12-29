"""Conditional calculation from the original signed twist and cosine boxes.
Python 3.10+, isolated mode. The dynamics and historical terminal data are
shared with BrakeAtlas. The phase coupling and exact arithmetic below use
two vectors, an alternative sine test and split integrals for zeta(3).
Run: python3 -IB independent.py PATH_TO_BRAKEATLAS PATH_TO_TABLES
"""
from pathlib import Path
from fractions import Fraction as Q
import hashlib, sys, runpy, contextlib, io
from math import factorial
if not (__debug__ and sys.flags.isolated and len(sys.argv)==3):
    raise SystemExit(__doc__)
base, tables = map(Path,sys.argv[1:])
for name,h in [
        ('public_jet.py','2f762db0f7bae670ae2e226f010ef5ddb28a3a2ae14fadf5572d2a8e973307a4'),
        ('check.py','ede59246fde27e3439467f93e2f213bfaefb1826329fe241aaab859c01a38599'),
        ('verification.txt','fd75f39040a5aaa963d157f10e07bf38fbb1faf1505e08ff28a3cefb1c98b2b7')]:
    assert hashlib.sha256((base/name).read_bytes()).hexdigest()==h,name
sys.argv=[str(base/'public_jet.py'),str(tables)]
with contextlib.redirect_stdout(io.StringIO()) as captured:
    r=runpy.run_path(sys.argv[0],run_name='__main__')
assert captured.getvalue()==(base/'verification.txt').read_text()
print("Underlying four-table implication and transcript checked.")
# pi = 4(atan(1/2) + atan(1/3)) by addition, both angles in (0, pi/4).
def lower_tan(c):
    return sum(Q((-1)**i,(2*i+1)*c**(2*i+1)) for i in range(180))
pi0 = 4*(lower_tan(2)+lower_tan(3))
pi1 = pi0 + 8*Q(1,361*2**361)
assert 3<pi0<pi1<4
# pi interval endpoint, replace by a decimal lower bound with absolute
# error < 2e-102. For |t|<1 the degree 99 Taylor remainder is <=1/100!.
dec=(10**102*pi0)//1
pl=Q(dec,10**102)
assert 0<pi1-pl<2*Q(1,10**102)
def test_sin(x):
    assert 0<x<Q(1,2)
    t=pl*(Q(1,2)-2*x)
    assert abs(t)<1
    y=Q(0)
    for j in range(49,-1,-1):
        y=1-y*t*t/((2*j+2)*(2*j+3))
    y*=2*t
    err=2*(pi1-pl)+Q(2,factorial(100))
    return y-err,y+err
angles=[
    (3808505367748615859287106058282100604514861537041453025983997284510954055427373847,
     3808505367748615859287106058282100604514861537041453025983997284510954064392710881),
    (1843219777060908834202684808368147954549694199463951512591738212812725744055255775,
     1843219777060908834202684808368147954549694199463951512591738212812725772280427128)]
grid=10**82
D=r['D']
for (l,h),z in zip(angles,r['indices'],strict=True):
    assert test_sin(Q(l,grid))[0]>Q(z.h,D)>=Q(z.l,D)>test_sin(Q(h,grid))[1]
print("Direct sine brackets passed.")
rows=[
    (30534584297199137416944356590518521083833680991,11629112819785551198182540650564781899852563671,5628194966093092172665853826893474820648047146),
    (-168444945548791893398672460855876684429750849937,-64152347929269724402951457188764408802697364661,-31048105498148112163042046123951568985623557209)]
def box(row):
    d,a,b=row
    return [sorted(Q(d*u-i*grid,grid) for u in interval) for interval,i in zip(angles,(a,b))]
e,f=map(box,rows)
assert e[0][0]>0 and e[1][0]>0 and f[0][0]>0>f[1][1]
eta=Q(1272,10**27)
for j in (0,1):
    # Both errors in this coordinate evaluate at the same frequency.
    # The sum of their absolute values is convex, so test endpoints.
    b=max(sum(abs(row[0]*u-row[1+j]*grid) for row in rows) for u in angles[j])
    assert Q(b,2*grid)<eta
    print('Coordinate',j+1,'cover radius times 10^27 below',1+b*10**27//(2*grid))
for row in (e,f):
    assert sum(max(map(abs,vec)) for vec in row)*10**23<1
print("Two independent short vectors certify torus covering and finite nonresonance.")
# Absolute values conditional on the same T and S, computed from the
# original integers. The denominator 2^53 is the physical step unit.
P=Q(62*sum(r['data'][6]),2**53)
assert P==Q(378239953457975,281474976710656)
S=1/P
assert S<Q(745,1000)
T=[[tuple(Q(i,D) for i in (v.l,v.h)) for v in row] for row in r['T']]
assert min(l for row in T for l,h in row)>0
assert max(T[0][1][0],T[1][0][0])<=min(T[0][1][1],T[1][0][1])
a,b=T[0];c,d=T[1]
A=( (a[0]*d[0]-b[1]*c[1])/(4*pi1**2), (a[1]*d[1]-b[0]*c[0])/(4*pi0**2))
L=( (a[0]+d[0])/(2*pi1), (a[1]+d[1])/(2*pi0))
W=sum(h for row in T for l,h in row)/(2*pi0)
assert 0<A[0]<=A[1]<1700000 and L[1]<3000 and W<3500
assert all(T[i][i][0]>T[i][1-i][1] and sum(h for l,h in T[i])/(2*pi0)<2500 for i in (0,1))
# zeta(3)=1/2 int_0^1 log(x)^2/(1-x) dx. On [0,1/2] expand
# (1-x)^(-1) directly. On the other half set u=1-x and use
# [u^j]log(1-u)^2=2 H_{j-1}/j. Each combined bracket is <4.
n=150
l2=sum(Q(1,j*2**j) for j in range(1,n+1))
def zeta3(l):
    v=h=Q(0)
    for j in range(1,n+1):
        v+=(l*l/(2*j)+(l+h)/j**2+Q(1,j**3))/2**j
        h+=Q(1,j)
    return v
z3=(zeta3(l2),zeta3(l2+Q(1,2**n))+Q(4,2**n))
z2=pi0**2/6,pi1**2/6
def coeff(t):
    return Q(4,3)*A[t]*S**3/z3[1-t]+L[t]*S**2/z2[1-t]
lo,hi=coeff(0),coeff(1)
assert 0<hi-lo<Q(1,10**20)
N=10**28
assert sum(Q(65,28)**i/factorial(i) for i in range(16))>10
err=6*eta*3500*S**2*z2[1]+9*eta*S*66+50000*S**2/N
assert err<Q(25,10**21)
def out(u,q,up=False):
    z=(-1 if up else 1)*u*10**q
    j=(-1 if up else 1)*(z//1)
    return f"{j//10**q}.{j%10**q:0{q}d}"
print("Ideal C in",out(lo,25),out(hi,25,True))
print("Error below",out(err,28,True))
print("Lower and upper limits in",out(lo-err,21),out(hi+err,21,True))
assert lo-err>Q("739421.504786966911115315975") and hi+err<Q("739421.504786966911115316027")
# Bad masks, axial losses, and the count of distinct periods.
M=6001**2
phi=(12+9*(2*M+Q(M*M,2)))*eta
f=4*(A[1]+W+1)+2*L[1]+4
axis=L[1]*S**2+4*S
sep=(lo-err-f*S*phi-axis)/4
assert phi<Q(1,10**7) and f<7000000 and axis<1648
assert sep>184440 and 184440>247800*Q(7442,10000)>247800*S
print("Critical distinct-value count lower coefficient exceeds",out(sep,2))
print("Critical multiplicity threshold can exceed",out(sep/S,2))
print("All bounds conditional on the flight enclosures and analytic deductions.")
