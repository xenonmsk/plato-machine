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

# This study exact rank uppers from a complete certified local image where actual 4 halves +4 torsion span target size.
# No p-adic sampled points, no finite-place sieve for row roots. Elementary support restriction proof in PROOF.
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
hist=collections.Counter();records=[];exact=[];best=[];H=hashlib.sha256()
for n,(A,B) in enumerate(sorted(frames)):
 r=[sqrtq(b) for b in B];L=math.lcm(*(x.denominator for x in r));r=[int(x*L) for x in r];d=math.gcd(*r);r=[x//d for x in r];s=Q(L,d)**2
 E=[-x*x for x in r];A1=[a*s for a in A]
 ps=[{-1} for _ in E]
 for i,j in itertools.combinations(range(5),2):
  fac=pf(r[i]-r[j])|pf(r[i]+r[j]);ps[i]|=fac;ps[j]|=fac
 primes=sorted(set.union(*ps)-{-1})
 ts=[[Q(math.prod(E[j]-E[k] for k in range(5) if k!=j) if j==i else E[i]-E[j]) for j in range(5)] for i in range(4)]
 hs=[]
 for a in A1:
  u=[sqrtq(a-e) for e in E]; hs.append([math.prod(u[j]+u[i] for i in range(5) if i!=j) for j in range(5)])
 src=ts+hs
 variables=[(j,p) for j in range(5) for p in sorted(ps[j])]
 eq=[]
 for p in {-1}|set(primes):
  eq.append(sum(1<<i for i,(j,q) in enumerate(variables) if q==p))
 # exact real image from signs: split odd polynomial F≥0 intervals plus branch points.
 # these are correct regardless which real source marks present
 ee=sorted(E);real=basis([lvec(x,0) for x in ts])
 for x in [Q(ee[0]+ee[1],2),Q(ee[2]+ee[3],2),Q(ee[4]+1)]:
  # only F>=0 intervals: for ascending 5 roots positive on (e1,e2),(e3,e4),(e5,inf)
  # avoid floating: signs only comparison
  v=[Q(-1) if x<e else Q(1) for e in E];assert math.prod(v)>0
  real=basis(list(real.values())+[lvec(v,0)])
 assert len(real)==2
 spans=[];unpaid=[]
 for p in [0]+primes:
  Bp=real if p==0 else basis(lvec(v,p) for v in src)
  expected=2 if p==0 else 6 if p==2 else 4
  assert len(Bp)<=expected
  if len(Bp)<expected:
   unpaid.append((p,len(Bp)));continue
  spans.append((p,len(Bp)))
  w=1 if p==0 else 3 if p==2 else 2 
  vv=[red(loc(Q(q),p)<<(w*j),Bp) for j,q in variables]
  for k in range(5*w):
   e=sum(1<<i for i,v in enumerate(vv) if (v>>k)&1)
   if e:eq.append(e)
 Bb=basis(eq);assert ranklow(eq)==len(Bb);dim=len(variables)-len(Bb);assert dim>=8,(n,dim)
 # Independently encode all eight actual vectors by extracting parity only on proved support; remainder must be square.
 masks=[]
 for vv in src:
  vmask=0
  for j,value in enumerate(vv):
   x=abs(value)
   if value<0:vmask|=1<<variables.index((j,-1))
   for p in ps[j]-{-1}:
    h=vp(x.numerator,p)-vp(x.denominator,p)
    if h&1:vmask|=1<<variables.index((j,p));x/=p
   assert sq(x)
  assert all((vmask&e).bit_count()%2==0 for e in eq)
  masks.append(vmask)
 assert ranklow(masks)==8
 rupper=dim-4
 hist[rupper]+=1
 rec=[n,rupper,len(primes),len(variables),spans,unpaid,E,[str(x) for x in A1]]
 H.update((json.dumps(rec,separators=(',',':'))+'\n').encode())
 if rupper==4:exact.append(n)
 records.append(rec)
 if n%50==49: print('progress upper',n+1,flush=True)
print('rank-upper distribution',dict(sorted(hist.items())))
print('exact rank4 frame IDs',json.dumps(exact))
print('first exact/best',json.dumps(sorted(records,key=lambda r:(r[1], max(abs(x) for x in r[-2])))[:3],separators=(',',':')))
print('certificate digest',H.hexdigest())

