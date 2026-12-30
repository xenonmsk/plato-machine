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

# This study exact global Kummer images of Zarhin halves, quotient by actual rational 2-torsion.
def vecprod(vs):
 z=[Q(1)]*5
 for v in vs:z=[a*b for a,b in zip(z,v)]
 return z
def eqclass(v,w):return all(sq(a/b) for a,b in zip(v,w))
def combs(r,k):return sum(math.prod(t) for t in itertools.combinations(r,k))
def maskproduct(bank,m):return vecprod(v for i,v in enumerate(bank) if (m>>i)&1)
rankstats=collections.Counter(); data=[]; relations=[]; digest2=__import__('hashlib').sha256();check=0
for n,(A,B) in enumerate(sorted(frames)):
 es=[-b for b in B];F=prodpoly(es)
 tors=[ [ (math.prod(es[j]-es[k] for k in range(5) if k!=j) if j==i else es[i]-es[j]) for j in range(5)] for i in range(4)]
 T=[maskproduct(tors,m) for m in range(16)]
 assert all(not eqclass(T[i],[Q(1)]*5) for i in range(1,16)), 'nontrivial rational 4-torsion'
 HV=[];U=[]
 for a in A:
  r=[-sqrtq(a-e) for e in es]; y=-math.prod(r)
  s1,s2,s3,s4,s5=[combs(r,k) for k in (1,2,3,4,5)]
  # theorem 3.2 Zarhin: u=(x-a)^2-s2(x-a)+s4, v=(s1s2-s3)(x-a)+(s5-s1s4)
  x0=[-a,Q(1)]; u=add(sub(mul(x0,x0),scale(x0,s2)),[s4]); v=add(scale(x0,s1*s2-s3),[s5-s1*s4])
  assert rem(sub(F,mul(v,v)),u)==[0]
  assert cantor((u,v),(u,v),F)==([-a,Q(1)],[y])
  vals=[ev(u,e) for e in es]
  assert all(vals[j]==math.prod(r[j]+r[i] for i in range(5) if i!=j) for j in range(5))
  assert all(z>0 for z in vals)
  HV.append(vals);U.append((u,v));check+=1
 R=[]
 for mask in range(1,16):
  w=maskproduct(HV,mask)
  z=[k for k,t in enumerate(T) if eqclass(w,t)]
  assert len(z)<=1
  if z:R.append((mask,z[0]))
 # kernel subspace of F2^4 -> quotient J/2J by J[2] images
 assert len(R)+1 in (1,2,4,8,16)
 d=4-(len(R)+1).bit_length()+1
 assert 0<=d<=4
 rankstats[d]+=1
 rec=[n,list(map(str,A)),list(map(str,B)),R,[list(map(str,v)) for v in HV],[list(map(str,v)) for v in T]]
 digest2.update((json.dumps(rec,separators=(',',':'))+'\n').encode())
 if d<=2:data.append([n,d,R,frames[A,B],list(map(str,A)),list(map(str,B))])
 if R:relations.append([n,R])
print('all halves independently doubled exact',check,'rank-lower distribution',dict(sorted(rankstats.items())))
print('all Kummer records SHA256',digest2.hexdigest())
print('rank<=2 lower cases',json.dumps(data,separators=(',',':')))
print('relation records',json.dumps(relations,separators=(',',':')))

