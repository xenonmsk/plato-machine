from math import comb,factorial,prod,isqrt
from fractions import Fraction as Q
from itertools import product,combinations
from collections import Counter,defaultdict
C=Counter()
def ck(v,k):
 assert v,k
 C[k]+=1
def determinant(a,b,c):
 return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def vp(a,p):
 j=0
 while a%p==0:
  a//=p;j+=1
 return j
def binom(z,j):
 z=prod(z-h for h in range(j))
 assert z%factorial(j)==0
 return z//factorial(j)
def line(a,b,r,pts,w,p):
 return [(point,wi) for point,wi in zip(pts,w) if (a*point[0]+b*point[1]-r)%p==0]
def dirs(p):return [(1,lam,0,1) for lam in range(p)]+[(0,1,-1,0)]
def slot(pts,w,p,E,H,D):
 a,b,c,d=D
 assert a*d-b*c==1
 ans=[]
 # Use accumulated occupied fibre dictionary to avoid enormous zero coordinates.
 buckets=defaultdict(list)
 for (x,y),wi in zip(pts,w):
  if wi:
   z=a*x+b*y;r=z%p
   buckets[r].append((wi,(z-r)//p,c*x+d*y))
 for r,vals in sorted(buckets.items()):
  for j in range(E):
   depth=E-j-vp(factorial(j),p)
   if depth<=0:continue
   for l in range(H+1):
    val=sum(wi*binom(u,j)*v**l for wi,u,v in vals)%p**depth
    if val:ans.append((r,j,l,val))
 return tuple(ans)
def check_slot_consequence(pts,w,p,E,H,D):
 a,b,c,d=D
 mod=p**E
 for r in sorted(set((a*x+b*y)%p for x,y in pts)):
  rows=line(a,b,r,pts,w,p)
  for t in range(H+1):
   for j in range(t+1):
    ck(sum(wi*x**j*y**(t-j) for (x,y),wi in rows)%mod==0,'actual-fibre-polynomial')
  for n in range(9):
   for j in range(min(n,H-1)+1):
    for typ in range(3):
     s=sum(wi*[1,x,y][typ]*comb(n,j)*(a*x+b*y)**(n-j)*(c*x+d*y)**j for (x,y),wi in rows)
     ck(s%mod==0,'literal-weighted-jet-per-fibre')
# Actual N7 exact physical small cap; enumerate all same-hash collisions, including negative z/v and p=2.
pts=[(0,0),(0,2),(1,4),(1,5),(2,1),(2,3),(3,0),(3,6),(4,3),(4,5),(5,1),(5,2),(6,4),(6,6)]
ck(Counter(x for x,y in pts)==Counter(y for x,y in pts)=={n:2 for n in range(7)},'full-N7')
ck(all(determinant(*a)!=0 for a in combinations(pts,3)),'full-N7-no3')
cube=list(product((0,1), repeat=7))
def physical(bits):return tuple(j for x in bits for j in (x,-x))
stats=[]
for p,E,H,D in [(2,1,1,(1,0,0,1)),(2,2,1,(-1,0,0,-1)),(2,3,2,(1,-2,0,1)),(3,1,1,(1,1,0,1)),(3,2,1,(0,-1,1,0)),(5,1,2,(1,-3,0,1))]:
 bank=defaultdict(list)
 for bits in cube:bank[slot(pts,physical(bits),p,E,H,D)].append(bits)
 coll=set()
 for group in bank.values():
  for u,v in combinations(group,2):
   w=tuple(a-b for a,b in zip(u,v));coll.add(w)
 for w in coll:
  weights=physical(w)
  ck(slot(pts,weights,p,E,H,D)==(),'difference-hash-zero')
  ck(all(weights[i]+weights[i+1]==0 for i in range(0,len(pts),2)),'row-balance')
  check_slot_consequence(pts,weights,p,E,H,D)
 stats.append((p,E,H,D,len(bank),len(coll)))
print('N7 exact slot collision counts',stats)
ck(sum(x[-1] for x in stats)>0,'nontrivial-collisions')
# Construct new two sparse real no-three physical row blocks. Simultaneous one aliasfree
# medium prime pack AND a separate all-direction exact low degree on two aliased cells.
ell=5;p=10007;M=32;gap=p*10+3000
ck(all(p%d for d in range(2,isqrt(p)+1)),'medium-prime')
first=[(ell*p*i,ell*(i*i+i+gap*b)) for i in range(M) for b in (0,1)]
sx=ell*p*(M+20)+1
# choose y shift by deterministic finite trial; preserve residues (1,2) mod ell.
for ty in range(1,51):
 sy=ell*(10**9+ty)+2
 second=[(x+sx,y+sy) for x,y in first]
 actual=first+second
 if all(determinant(*a)!=0 for a in combinations(actual,3)):break
else:raise AssertionError('no sparse geometry')
ck(len(actual)==128 and len(set(actual))==128,'actual-sparse-distinct')
ck(len({(x%p,y%p) for x,y in actual})==128,'same-medium-all-distinct')
ck(set((x%ell,y%ell) for x,y in actual)=={(0,0),(1,2)},'two-actual-small-cells')
base=[(-1)**i.bit_count() for i in range(M)]
for n in range(5):ck(sum(w*i**n for i,w in enumerate(base))==0,'Prouhet-direct')
W=[]
for branch in (0,1):
 W.append(tuple(v for j in (0,1) for w in base for v in ((w if j==branch else 0),(-w if j==branch else 0))))
ck([[w[i] for w in W] for i in (0,2*M)]==[[1,0],[0,1]],'literal-unimodular-pivot')
# all four binary pivot traces arise from common base induced by signs, not affine assumption.
actual_bits0=tuple(0 if s==1 else 1 for s in base)*2
for bits in product((0,1),repeat=2):
 rowbits=tuple(v if not bits[k//M] else 1-v for k,v in enumerate(actual_bits0))
 w=physical(tuple(a-b for a,b in zip(rowbits,actual_bits0)))
 ck(w==tuple(sum(t*c[i] for t,c in zip(bits,W)) for i in range(len(actual))),'physical-common-base')
 # medium axial depth2 length2, and all ell+1 small direction slots depth2 length2.
 for pp,dd in [(p,(1,0,0,1))]+[(ell,d) for d in dirs(ell)]:
  ck(slot(actual,w,pp,2,2,dd)==(),'common-real-slot')
  check_slot_consequence(actual,w,pp,2,2,dd)
 # genuine exact local scaled polynomial moments degree<=3, independently all.
 for ca,cb in product(range(ell),repeat=2):
  rows=[((x-ca)//ell,(y-cb)//ell,wi) for (x,y),wi in zip(actual,w) if (x%ell,y%ell)==(ca,cb)]
  for t in range(4):
   for j in range(t+1):
    ck(sum(ww*u**j*v**(t-j) for u,v,ww in rows)==0,'actual-local-exact')
 # direct same-axis two-row coefficient test for both jets, actual all monomial maps degree 8.
 for beta in range(9):
  for gamma in range(9-beta):
   for typ in range(3):
    vals=[0,0]
    for j in (0,1):
     if j>=beta and j-beta<=gamma:
      vals[j]=sum(wi*[1,x,y][typ]*(-1)**gamma*comb(gamma,j-beta)*x**(gamma-j+beta)*y**(j-beta) for (x,y),wi in zip(actual,w))
    ck(vals[0]%p**2==vals[1]%p**2==0,'actual-medium-unit-tensors')
for Wj in W:
 # actual unique medium indicator fails full primal, no division by alias multiplicity.
 idx=next(i for i,w in enumerate(Wj) if w)
 a,b=actual[idx]
 vals=[(1-pow(x-a,p-1,p))*(1-pow(y-b,p-1,p))%p for x,y in actual]
 ck(vals[idx]==1 and sum(vals)==1,'complete-primal-selector')
 ck(sum(w*v for w,v in zip(Wj,vals))%p==Wj[idx]%p!=0,'same-weight-medium-primal-fails')
print('NEW sparse fixture',len(actual),'physical rows',len(actual)//2,'ell',ell,'p',p,'gap',gap,'sx',sx,'sy',sy,'two medium-unique pivots')
# Integer Radon exact over repeated physical residues, with every possible omitted direction adverse.
for p0 in (2,3,5,7,11):
 P=[(i+p0*(j%3),j+p0*(i%2)) for i,j in product(range(p0),repeat=2)]+[(p0,2*p0),(0,0)]
 F=[(-1)**i*(i+3)**2 for i in range(len(P))]
 T=sum(F)
 for c in product(range(p0),repeat=2):
  tot=sum(sum(w for z,w in zip(P,F) if (a*(z[0]-c[0])+b*(z[1]-c[1]))%p0==0) for a,b,_,_ in dirs(p0))
  cell=sum(w for z,w in zip(P,F) if (z[0]%p0,z[1]%p0)==c)
  ck(tot==T+p0*cell,'backprojection-integer')
 for E in (1,2,3,4):
  coeff=p0**(E-1)
  ck((p0*coeff)%p0**E==0 and coeff%p0**E!=0,'one-p-loss-sharp')
 for omitted in dirs(p0):
  a,b,_,_=omitted
  cloud=list(product(range(p0),repeat=2))
  f=[int((a*x+b*y)%p0==0)-int((a*x+b*y)%p0==1) for x,y in cloud]
  for d in dirs(p0):
   aa,bb,_,_=d
   for r in range(p0):
    v=sum(w for (x,y),w in zip(cloud,f) if (aa*x+bb*y)%p0==r)
    ck(v==0 if d!=omitted else v==p0*(int(r==0)-int(r==1)),'all-omitted-directions-adverse')
# Independent exact entropy using directed series for exp and inequality -(1-x)ln(1-x)<=x-x^2/2.
def exp_bounds(x,m=40):
 lo=sum(x**j/factorial(j) for j in range(m+1))
 tail=x**(m+1)/factorial(m+1)/(1-x/(m+2));return lo,lo+tail
ck(exp_bounds(Q(3913,1000))[0]>50,'log50-upper')
ck(exp_bounds(Q(2526,1000))[0]>Q(25,2),'log12.5-upper')
ck(exp_bounds(Q(693,1000))[1]<2,'log2-lower')
bound=sum(x*l+x-x*x/2 for x,l in ((Q(2,100),Q(3913,1000)),(Q(8,100),Q(2526,1000))))
ck(bound<Q(377,1000) and bound+Q(301,1000)<Q(693,1000),'entropy-strict-directed')
ck(Q(8,3)*Q(45,100)**3==Q(243,1000),'small-asymptotic')
# Arch inequality with log_N2≤.1: .45*(4d+3-s)>1.1+.65s for every 0≤s≤d.
for d in range(1,101):
 for s in range(d+1):ck(Q(45,100)*(4*d+3-s)>Q(11,10)+Q(65,100)*s,'integer-arch-paid')

# Independent confluence: literal homogeneous coefficients with infinity and nonminimal integer lifts,
# including degrees beyond p. No affine Vandermonde template.
def rank_mod(A,p):
 A=[[z%p for z in v] for v in A];k=0
 for j in range(len(A[0])):
  u=next((i for i in range(k,len(A)) if A[i][j]),None)
  if u is None:continue
  A[k],A[u]=A[u],A[k];co=pow(A[k][j],-1,p)
  A[k]=[z*co%p for z in A[k]]
  for i in range(k+1,len(A)):
   if A[i][j]:
    c=A[i][j];A[i]=[(a-c*b)%p for a,b in zip(A[i],A[k])]
  k+=1
  if k==len(A):break
 return k
def homogeneous_jet(k,j,order,D):
 A,B,C,D0=D
 return sum(comb(k-j,u)*A**(k-j-u)*C**u*comb(j,order-u)*B**(j-order+u)*D0**(order-u) for u in range(max(0,order-j),min(order,k-j)+1))
for p0 in (2,3,5,7):
 directions=[(1,la+p0*(la-2),0,1) for la in range(p0)]+[(p0,1,-1,0)]
 for omitted in range(len(directions)):
  choice=[D for i,D in enumerate(directions) if i!=omitted]
  for lengths in (tuple(1+(i%3) for i in range(len(choice))),tuple(3 for _ in choice)):
   R=sum(lengths)
   for k in (R-1,R+3):
    mat=[[homogeneous_jet(k,j,h,D) for j in range(k+1)] for D,H in zip(choice,lengths) for h in range(H)]
    ck(rank_mod(mat,p0)==R,'direct-homogeneous-multijet-unit-rank')

for k,v in sorted(C.items()):print(k,v)
print('TOTAL',sum(C.values()))
