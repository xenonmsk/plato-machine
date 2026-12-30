from itertools import product,combinations
from math import comb,factorial
from fractions import Fraction as F
from collections import Counter,defaultdict
C=Counter()
def ck(v,k):
 assert v,k
 C[k]+=1
def dist(a,b):return sum(x!=y for x,y in zip(a,b))
def trace(x,J):return tuple(x[j] for j in J)
def largest_shatter(A,n):
 for d in range(n,-1,-1):
  for J in combinations(range(n),d):
   if len({trace(x,J) for x in A})==2**d:return J
 return ()
def bits(n):return list(product((0,1),repeat=n))
# all finite cube families n<=3: exact Sauer and code packing.
for n in range(1,4):
 cube=bits(n)
 for mask in range(1,1<<len(cube)):
  A=[v for i,v in enumerate(cube) if mask>>i&1]
  J=largest_shatter(A,n)
  ck(len(A)<=sum(comb(n,j) for j in range(len(J)+1)),'sauer-exhaustive')
  G=[];rad=1
  for x in A:
   if all(dist(x,y)>rad for y in G):G.append(x)
  ck(len(G)*sum(comb(n,j) for j in range(rad+1))>=len(A),'packing-cover')
  ck(all(dist(x,y)>rad for x,y in combinations(G,2)),'packing-distance')
# Explicit actual full N7 cap from R706/R662. Integer row differences y, exact same sum fibre.
old=[(0,0),(0,2),(1,4),(1,5),(2,1),(2,3),(3,0),(3,6),(4,3),(4,5),(5,1),(5,2),(6,4),(6,6)]
def det(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
ck(len(set(old))==14 and Counter(x for x,y in old)==Counter(y for x,y in old)=={i:2 for i in range(7)},'actual-cap-margins')
ck(all(det(*t) for t in combinations(old,3)),'actual-cap-no3')
g=[old[2*i][1]-old[2*i+1][1] for i in range(7)]
fib=defaultdict(list)
for x in bits(7):fib[sum(a*b for a,b in zip(x,g))].append(x)
A=max(fib.values(),key=len);J=largest_shatter(A,7);assert len(J)>=2
base=next(x for x in A if trace(x,J)==(0,)*len(J))
sgn=[1-2*v for v in base];bv=[a*b for a,b in zip(sgn,g)];comp=[i for i in range(7) if i not in J]
for t in bits(len(J)):
 x=next(x for x in A if trace(x,J)==t);w=[a-b for a,b in zip(x,base)]
 ck(sum(a*b for a,b in zip(w,g))==0,'actual-exact-shattered')
 ck(all(b*sgn[i]>=0 for i,b in enumerate(w)),'sign-coherence')
 ck(sum(bv[j]*v for j,v in zip(J,t))==-sum(bv[i] for i in comp if w[i]),'exact-binary-zonotope')
for j in range(len(J)):
 t=tuple(int(i==j) for i in range(len(J)));x=next(x for x in A if trace(x,J)==t)
 ck(tuple(x[i]-base[i] for i in J)==t,'unit-pivot')
for y in (-7,-2,1,5):
 ck(sum(max(0,-y*bv[j]) for j in J)<=sum(max(0,y*bv[i]) for i in comp),'directed-cut')
 ck(sum(abs(y*bv[j]) for j in J)<=sum(abs(y*bv[i]) for i in comp),'absolute-cut')
print('actual N7 exact y-moment fibre',len(A),'pivot',J,'base',base)
# Exact Radon backprojection including repeated physical residue cells.
def dirs(p):return [(1,l,0,1) for l in range(p)]+[(0,1,-1,0)]
for p in (2,3,5,7):
 for E in (1,2,3):
  pts=[(x+p*(x%2),y+p*(y%2)) for x in range(p) for y in range(p)]+[(p,0),(0,p)]
  ww=[(i*7%5)-2 for i in range(len(pts))]
  for a,b in ((0,0),(1,0),(0,1),(2,1)):
   ff=[w*x**a*y**b for (x,y),w in zip(pts,ww)];tot=sum(ff)
   for c in product(range(p),repeat=2):
    ll=sum(sum(z for (x,y),z in zip(pts,ff) if (A*x+B*y-A*c[0]-B*c[1])%p==0) for A,B,_,_ in dirs(p))
    cell=sum(z for (x,y),z in zip(pts,ff) if (x%p,y%p)==c)
    ck(ll==p*cell+tot,'radon-integer')
  # Sharp one-p loss, line equations modulo p^E NOT cell equations at that depth.
  f={(x,y):p**(E-1) for x,y in product(range(p),repeat=2)}
  ck(all(sum(v for (x,y),v in f.items() if (A*x+B*y-r)%p==0)%p**E==0 for A,B,_,_ in dirs(p) for r in range(p)),'radon-sharp-lines')
  ck(f[0,0]%p**E!=0,'radon-sharp-cell')
 # Missing vertical z=x: weights depending only on x with sum zero.
 f={(x,y):int(x==0)-int(x==1) for x,y in product(range(p),repeat=2)}
 ck(all(sum(v for (x,y),v in f.items() if (A*x+B*y-r)%p==0)==0 for A,B,_,_ in dirs(p) if (A,B)!=(1,0) for r in range(p)),'omitted-direction-adverse')
 ck(sum(v for (x,y),v in f.items() if x==0)!=0,'omitted-direction-actual')
# Nonzero real sparse cap with two actual cells and exact local moments, rank2 unit pivots.
p=3;Nloc=32;Cgap=2000
basepts=[(i,i*i+t*Cgap) for i in range(Nloc) for t in (0,1)]
U=[(p*x,p*y) for x,y in basepts]+[(p*x+121,p*y+30000001) for x,y in basepts]
ck(len(set(U))==len(U),'sparse-distinct')
ck(all(det(*t) for t in combinations(U,3)),'sparse-no3')
w=[]
for which in range(2):
 col=[]
 for j in range(2):
  for i in range(Nloc):
   a=(-1)**i.bit_count() if j==which else 0
   col.extend((a,-a))
 w.append(col)
ck(w[0][0]==w[1][2*Nloc]==1 and w[0][2*Nloc]==w[1][0]==0,'sparse-unit-rank')
for W in w:
 for c in product(range(p),repeat=2):
  for j in range(4):
   for a in range(j+1):
    b=j-a
    ck(sum(ww*((x-c[0])//p)**a*((y-c[1])//p)**b for (x,y),ww in zip(U,W) if (x%p,y%p)==c)==0,'exact-scaled-child')
def vp(n,p):
 e=0
 while n%p==0:n//=p;e+=1
 return e
def bc(u,j):return 1 if j==0 else __import__('math').prod(u-i for i in range(j))//factorial(j)
E=3;H=1;M=p**E
for W in w:
 for A,B,C0,D0 in dirs(p):
  ck(A*D0-B*C0==1,'direction-unit')
  for r in range(p):
   qq=[(wi,(A*x+B*y-r)//p,C0*x+D0*y,x,y) for wi,(x,y) in zip(W,U) if (A*x+B*y)%p==r]
   for j in range(E):
    ee=E-j-vp(factorial(j),p)
    if ee<=0:continue
    for l in range(H+1):
     ck(sum(wi*bc(u,j)*v**l for wi,u,v,x,y in qq)%p**ee==0,'sparse-hash')
   for j in range(H+1):
    for a in range(j+1):
     ck(sum(wi*x**a*y**(j-a) for wi,u,v,x,y in qq)%M==0,'all-direction-weighted')
  for d0 in range(7):
   for j in range(min(d0,H-1)+1):
    for b0 in range(3):
     s=sum(wi*(1,x,y)[b0]*comb(d0,j)*(A*x+B*y)**(d0-j)*(C0*x+D0*y)**j for wi,(x,y) in zip(W,U))
     ck(s%M==0,'actual-ring-normal')
# Exact full coefficient-rank2 at chosen axial h=2 on same sparse masks; h=2 hash true through d=4.
k=5
def polmul(a,b,h=2):return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(h)]
def pp(a,n,h=2):
 r=[1,0]
 for i in range(n):r=polmul(r,a,h)
 return r
for beta in range(k+1):
 for gamma in range(k-beta+1):
  for b0 in range(3):
   S=0
   for idx,(x,y) in enumerate(U):
    z=polmul(pp([0,1],beta),pp([-x,-y],gamma))
    S+=(w[0][idx]*z[0]+w[1][idx]*z[1])*(1,x,y)[b0]
   ck(S%M==0,'literal-rank2-normal')
# Actual confluent jet functionals for rational branches and Vandermonde rank over F_p.
def rank(M,p):
 M=[list(map(lambda x:x%p,r)) for r in M];k=0
 for j in range(len(M[0])):
  i=next((i for i in range(k,len(M)) if M[i][j]),None)
  if i is None:continue
  M[k],M[i]=M[i],M[k];u=pow(M[k][j],-1,p);M[k]=[u*z%p for z in M[k]]
  for i in range(len(M)):
   if i!=k and M[i][j]:
    a=M[i][j];M[i]=[(x-a*y)%p for x,y in zip(M[i],M[k])]
  k+=1
 return k
for p0 in (5,7,11,13):
 for aa,bb in combinations(range(p0),2):
  for r,s in product((1,2,3),repeat=2):
   R=r+s
   mat=[[comb(t,j)*a**(t-j) if t>=j else 0 for t in range(R)] for a,H in ((aa,r),(bb,s)) for j in range(H)]
   ck(rank(mat,p0)==R,'jet-crt-rank')
# Exact characteristic-zero separator on actual points in a residue child; pair-lines avoid target.
for m in range(2,10):
 pts=[(x,x*x) for x in range(m)]
 for i,a in enumerate(pts):
  rem=[b for j,b in enumerate(pts) if i!=j]
  lines=[]
  for j in range(0,len(rem)-1,2):
   b,c=rem[j:j+2]
   lines.append((b[1]-c[1],c[0]-b[0],b[0]*c[1]-b[1]*c[0]))
  if len(rem)%2:lines.append((1,0,-rem[-1][0]))
  from math import prod
  evals=[prod(A*x+B*y+D for A,B,D in lines) for x,y in pts]
  ck(evals[i]!=0 and all(v==0 for j,v in enumerate(evals) if j!=i) and len(lines)==(m//2),'pair-line-separation')
# Directed exact entropy constants; rational log after power-of-two normalization.
def log0(x,N=80):
 t=(x-1)/(x+1);lo=2*sum(t**(2*i+1)/F(2*i+1) for i in range(N))
 er=2*t**(2*N+1)/((2*N+1)*(1-t*t));return lo,lo+er
l2,u2=log0(F(2))
def logb(x):
 k=0
 while x<1:x*=2;k-=1
 while x>2:x/=2;k+=1
 a,b=log0(x)
 return (a+k*l2,b+k*u2) if k>=0 else (a+k*u2,b+k*l2)
def H(q):
 a,b=logb(q);c,d=logb(1-q)
 return -q*b-(1-q)*d,-q*a-(1-q)*c
lo,hi=H(F(2,100));a,b=H(F(8,100))
ck(hi+b<F(377,1000) and hi+b+F(301,1000)<l2,'strict-entropy')
ck(F(8,3)*F(45,100)**3==F(243,1000),'small-invoice')
print('entropy exact interval',float(lo+a),float(hi+b),'ln2−.301',float(l2-F(301,1000)))
# Exact arch guard symbolic coarse logarithmic inequality (N large, ell>=N^.45 K<=2N^.55).
for d in range(1,200):
 e=4*d+4
 # log_N 2<=1/10 eventually; K log <=.65 and 2N<=N^1.1.
 for s in range(d+1):ck(F(45,100)*(e-1-s)>F(11,10)+F(65,100)*s,'arch-radon-guard')
# Exact negative control: no cast from bounded physical LEFT to global primal on old N7:
# use row difference within an even-y-gap row at p=2, all scalar x-fibre count/coordinate congruence;
# higher actual mixed binomial moments not generally forced (R706 fixture).
w0=[1,-1]+[0]*12
ck(sum(a*y for a,(x,y) in zip(w0,old))%2==0 and sum(a*y*y for a,(x,y) in zip(w0,old))%2==0,'old-even-gap')
ck(sum(a*y for a,(x,y) in zip(w0,old))%4!=0,'higher-depth-adverse')
for k,v in sorted(C.items()):print(k,v)
print('total exact checks',sum(C.values()))
