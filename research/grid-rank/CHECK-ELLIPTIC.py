import json,sys,itertools,math,collections
from fractions import Fraction as Q
def sq(x):
 return x>=0 and math.isqrt(x.numerator)**2==x.numerator and math.isqrt(x.denominator)**2==x.denominator
from pathlib import Path
D=json.load(open(Path(__file__).with_name('FRAMES.json')))
frames={(tuple(map(Q,g['rows'])),tuple(map(Q,g['columns']))):g['source_categories'] for g in D}
assert all(len(a)==4 and len(b)==5 and len(set(a))==4 and len(set(b))==5 and all(x+y>0 and sq(x+y) for x in a for y in b) for a,b in frames)
assert len(frames)==519 and all(min(b)>0 for a,b in frames)
bsets=collections.defaultdict(list)
for a,b in frames:bsets[b].append(a)

# independent rational polynomial arithmetic
def trim(a):
 a=list(map(Q,a))
 while len(a)>1 and not a[-1]:a.pop()
 return a
def add(a,b):
 z=[Q(0)]*max(len(a),len(b))
 for i,x in enumerate(a):z[i]+=x
 for i,x in enumerate(b):z[i]+=x
 return trim(z)
def neg(a):return [-x for x in a]
def sub(a,b):return add(a,neg(b))
def scale(a,c):return trim([x*c for x in a])
def mul(a,b):
 z=[Q(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):z[i+j]+=x*y
 return trim(z)
def div(a,b):
 a=trim(a);b=trim(b)
 if b==[0]:raise ZeroDivisionError
 q=[Q(0)]*max(1,(len(a)-len(b)+1))
 while a!=[0] and len(a)>=len(b):
  k=len(a)-len(b);v=a[-1]/b[-1];q[k]=v
  for i,t in enumerate(b):a[i+k]-=v*t
  a=trim(a)
 return trim(q),a
def exactdiv(a,b):
 q,r=div(a,b);assert r==[0];return q
def rem(a,b):return div(a,b)[1]
def ev(a,x):
 z=Q(0)
 for t in reversed(a):z=z*x+t
 return z
def prodpoly(xs):
 z=[Q(1)]
 for x in xs:z=mul(z,[-x,Q(1)])
 return z
def xgcd(a,b):
 r,s=trim(a),trim(b);p,q=[Q(1)],[Q(0)];t,u=[Q(0)],[Q(1)]
 while s!=[0]:
  z,j=div(r,s);r,s=s,j;p,q=q,sub(p,mul(z,q));t,u=u,sub(t,mul(z,u))
 c=r[-1];return scale(r,1/c),scale(p,1/c),scale(t,1/c)
def interp(xs,ys):
 z=[Q(0)]
 for i,x in enumerate(xs):
  f=prodpoly([v for j,v in enumerate(xs) if j!=i]);z=add(z,scale(f,ys[i]/ev(f,x)))
 return z
def sqrtq(x):
 assert sq(x)
 return Q(math.isqrt(x.numerator),math.isqrt(x.denominator))
def mono(a):return scale(a,1/a[-1])
def normalize(u,v,F):
 # Cantor reduction; degree <=2; u monic; u|F-v^2.
 u=mono(u);v=rem(v,u)
 assert rem(sub(F,mul(v,v)),u)==[0]
 while len(u)>3:
  u=mono(exactdiv(sub(F,mul(v,v)),u));v=rem(neg(v),u)
 assert rem(sub(F,mul(v,v)),u)==[0]
 return u,v
def cantor(D,E,F):
 u1,v1=D;u2,v2=E
 d0,e1,e2=xgcd(u1,u2);d,c1,c2=xgcd(d0,add(v1,v2))
 s1=mul(c1,e1);s2=mul(c1,e2)
 u=exactdiv(mul(u1,u2),mul(d,d))
 v=rem(exactdiv(add(add(mul(mul(s1,u1),v2),mul(mul(s2,u2),v1)),mul(c2,add(mul(v1,v2),F))),d),u)
 return normalize(u,v,F)
def addpoint(D,a,y,F):
 u,v=D
 if len(u)==3 and ev(u,a)!=0:
  V=add(v,scale(u,(y-ev(v,a))/ev(u,a)))
  U=mono(exactdiv(sub(F,mul(V,V)),mul(u,[-a,1])))
  return U,rem(neg(V),U)
 return cantor(D,([-a,Q(1)],[y]),F)
def inv(D):return D[0],neg(D[1])
def dsc(r):return r[1]**2-4*r[0]
def exterior(r,m):
 return len(r)==3 and r[-1]==1 and dsc(r)>0 and -r[1]/2>m and ev(r,m)>0
def gauss(M):
 M=[list(map(Q,r)) for r in M];k=0
 for j in range(3):
  z=next((i for i in range(k,len(M)) if M[i][j]),None)
  if z is None:return None
  M[z],M[k]=M[k],M[z];d=M[k][j];M[k]=[x/d for x in M[k]]
  for i in range(len(M)):
   if i!=k:
    d=M[i][j];M[i]=[x-d*y for x,y in zip(M[i],M[k])]
  k+=1
 if any(any(r[:3])==False and r[3] for r in M[3:]):return None
 return tuple(r[3] for r in M[:3])
def fit(R,K,F,A,B,Y):
 # Prior local-obstruction study retain first three A; eps signs [+ at a1,+ at a2,- at a3]
 if len(R)!=3:return None
 S=exactdiv(sub(F,mul(K,K)),R)
 z=[]
 for a,y in zip(A[:3],Y[:3]):
  r=ev(R,a);k=ev(K,a)
  if r!=0:c=(y-k)/r
  elif k+y!=0:c=ev(S,a)/(k+y)
  else:return None
  # L(a)=c*V(a), v unknown, L=l0+l1 x
  z.append([c,Q(1),a,c*a])
 sol=gauss(z)
 if sol is None:return None
 v,l0,l1=sol;V=[-v,Q(1)];L=[l0,l1];U=add(mul(V,K),mul(R,L))
 Q5=exactdiv(sub(mul(F,mul(V,V)),mul(U,U)),R)
 Q2=exactdiv(Q5,prodpoly(A[:3]))
 return V,L,U,Q2,Q5
import sympy,hashlib
def pf(n):
 n=abs(int(n));assert n>0
 F=sympy.factorint(n);assert math.prod(p**int(e) for p,e in F.items())==n and all(2<=p<2**64 and sympy.isprime(p) for p in F)
 return set(F)
def ranklow(vs):
 B={}
 for v in vs:
  while v:
   m=v&-v
   if m not in B:B[m]=v;break
   v^=B[m]
 return len(B)
def basis(vs):
 B={}
 for v in vs:
  while v:
   p=v.bit_length()-1
   if p not in B:B[p]=v;break
   v^=B[p]
 return B
def red(v,B):
 for k,b in sorted(B.items(),reverse=True):
  if v>>k&1:v^=b
 return v
def vp(n,p):
 n=abs(n);v=0
 while n and n%p==0:n//=p;v+=1
 return v
def loc(x,p):
 if p==0:return int(x<0)
 n,d=x.numerator,x.denominator
 a,b=vp(n,p),vp(d,p)
 n//=p**a;d//=p**b
 if p==2:
  u=n*pow(d,-1,8)%8; t={1:0,3:3,5:2,7:1}[u]
  return ((a-b)&1)|(t<<1)
 else:
  u=n*pow(d,-1,p)%p
  return ((a-b)&1)|(int(pow(u,(p-1)//2,p)!=1)<<1)
def lvec(v,p):
 w=1 if p==0 else (3 if p==2 else 2)
 return sum(loc(x,p)<<(w*j) for j,x in enumerate(v))
def maskproduct(bank,m):
 v=[Q(1)]*5
 for i,a in enumerate(bank):
  if m>>i&1:v=[x*y for x,y in zip(v,a)]
 return v
def sqrtq(x):assert sq(x);return Q(math.isqrt(x.numerator),math.isqrt(x.denominator))

# This study full square-root cover 15 elliptic quotient actual rank bounds on 40 certified genus2-rank4 frames
import hashlib
def eadd(P,Q0,e):
 if P is None:return Q0
 if Q0 is None:return P
 x,y=P;u,v=Q0
 a2=-sum(e)
 if x==u:
  if y+v==0:return None
  assert y==v and y!=0
  m=sum(math.prod(x-z for j,z in enumerate(e) if j!=i) for i in range(3))/(2*y)
 else:m=(v-y)/(u-x)
 w=m*m-a2-x-u;t=-y+m*(x-w)
 assert t*t==math.prod(w-z for z in e)
 return (w,t)
def eneg(P):return None if P is None else(P[0],-P[1])
def edelta(P,e):
 if P is None:return [Q(1)]*3
 x,y=P
 return [Q(math.prod(e[j]-e[k] for k in range(3) if k!=j) if x==e[j] else x-e[j]) for j in range(3)]
def ehalf(P,e):
 if P is None:return None
 a,b=P
 if not all(sq(a-z) for z in e):return None
 r=[-sqrtq(a-z) for z in e]
 if math.prod(r)!=-b:r[0]=-r[0]
 assert math.prod(r)==-b
 s1=sum(r);s2=sum(r[i]*r[j] for i,j in itertools.combinations(range(3),2));s3=math.prod(r)
 H=(a+s2,s3-s1*s2)
 assert H[1]**2==math.prod(H[0]-z for z in e) and eadd(H,H,e)==P
 return H
def elvec(v,p):
 w=1 if p==0 else (3 if p==2 else 2)
 return sum(loc(x,p)<<(w*j) for j,x in enumerate(v))
def erank(e,ps):
 # exact global rank bounds; monic integral roots
 ep=[(Q(z),Q(0)) for z in e[:2]]
 src=ep+ps
 vs=[edelta(p,e) for p in src]
 # global independence dimension by all squareclass products, no factorization of arbitrary point numerator
 def masked(m):
  v=[Q(1)]*3
  for i,t in enumerate(vs):
   if m>>i&1:v=[a*b for a,b in zip(v,t)]
  return v
 # few (< 8) known points, enumerate full kernel
 ker=sum(all(sq(a) for a in masked(m)) for m in range(1<<len(vs)))
 assert ker and ker&(ker-1)==0
 lo=len(vs)-(ker.bit_length()-1)-2
 # exact local image when generated spans have full dimension, otherwise omit that prime
 pp=[{-1} for _ in e]
 for i,j in itertools.combinations(range(3),2):
  fac=pf(e[i]-e[j]);pp[i]|=fac;pp[j]|=fac
 primes=sorted(set.union(*pp)-{-1})
 var=[(j,p) for j in range(3) for p in sorted(pp[j])]
 eq=[sum(1<<i for i,(j,q) in enumerate(var) if q==p) for p in {-1}|set(primes)]
 ee=sorted(e);rv=[Q(-1) if Q(ee[0]+ee[1],2)<t else Q(1) for t in e];assert math.prod(rv)>0
 rb=basis([elvec(rv,0)]+[elvec(v,0) for v in vs]);assert len(rb)==1
 paid=[]
 for p in [0]+primes:
  Bp=rb if p==0 else basis(elvec(v,p) for v in vs)
  target=1 if p==0 else 3 if p==2 else 2;assert len(Bp)<=target
  if len(Bp)<target:continue
  paid.append(p)
  w=1 if p==0 else 3 if p==2 else 2
  vv=[red(loc(Q(q),p)<<(w*j),Bp) for j,q in var]
  for k in range(3*w):
   a=sum(1<<i for i,v in enumerate(vv) if (v>>k)&1)
   if a:eq.append(a)
 Bq=basis(eq);assert ranklow(eq)==len(Bq)
 masks=[]
 for vv in vs:
  vmask=0
  for j,value in enumerate(vv):
   x=abs(value)
   if value<0:vmask|=1<<var.index((j,-1))
   for p in pp[j]-{-1}:
    h=vp(x.numerator,p)-vp(x.denominator,p)
    if h&1:vmask|=1<<var.index((j,p));x/=p
   assert sq(x)
  assert all((vmask&a).bit_count()%2==0 for a in eq)
  masks.append(vmask)
 assert ranklow(masks)==lo+2
 hi=len(var)-len(Bq)-2
 assert 0<=lo<=hi,(e,lo,hi)
 return lo,hi,len(primes),len(paid)
exact_ids=[2,42,46,48,54,56,67,84,127,144,166,173,192,194,198,215,225,247,261,263,269,292,293,299,309,334,335,343,350,382,401,414,429,442,444,495,498,513,515,516]
records=[];hist=collections.Counter();uncert=[]
for n in exact_ids:
 A,B=sorted(frames)[n]
 roots=[sqrtq(b) for b in B];L=math.lcm(*(x.denominator for x in roots));roots=[int(x*L) for x in roots];d=math.gcd(*roots);roots=[x//d for x in roots];s=Q(L,d)**2
 E=[-x*x for x in roots];A=[a*s for a in A]
 factors=[]
 for m in (3,4):
  for ids in itertools.combinations(range(5),m):
   es=[E[i] for i in ids]
   pts=[]
   if m==3:
    e=list(map(Q,es))
    for a in A:
     y=math.prod(sqrtq(a-z) for z in e)
     H=ehalf((a,y),e);assert H is not None
     pts.append(H)
   else:
    xi=max(es);others=[Q(t) for t in es if t!=xi]
    L0=math.prod(xi-z for z in others)
    e=[-L0/(xi-z) for z in others]
    assert all(x.denominator==1 for x in e)
    P=[]
    for a in A:
     y=math.prod(sqrtq(a-z) for z in es)
     p=(L0/(a-xi), L0*y/(a-xi)**2)
     assert p[1]**2==math.prod(p[0]-z for z in e)
     P.append(p)
    pts.append(P[0]);H=ehalf(P[0],e)
    if H is not None:pts.append(H)
    for p in P[1:]:
     D=eadd(p,eneg(P[0]),e);assert D is not None
     H=ehalf(D,e);assert H is not None,(n,ids,D,edelta(D,e))
     pts.append(H)
   rb=erank(e,pts)
   factors.append([list(ids),list(map(str,e)),list(rb)])
 lo=4+sum(r[-1][0] for r in factors);hi=4+sum(r[-1][1] for r in factors)
 rec=[n,lo,hi,factors];records.append(rec);hist[(lo,hi)]+=1
 print('frame full cover bounds',n,lo,hi,flush=True)
print('elliptic lower histogram',dict(sorted(collections.Counter(lo for _,_,_,fs in records for _,_,(lo,hi,*_) in fs).items())))
print('full-cover range',min(r[1] for r in records),min(r[2] for r in records),max(r[2] for r in records))
print('exact factor rank count',sum(lo==hi for _,_,_,fs in records for _,_,(lo,hi,*_) in fs),'of',len(records)*15)
print('best',json.dumps(sorted(records,key=lambda r:r[2])[:2],separators=(',',':')))
print('digest',hashlib.sha256(json.dumps(records,separators=(',',':')).encode()).hexdigest())

