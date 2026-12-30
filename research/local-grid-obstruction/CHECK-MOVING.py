import json,sys,itertools,math,collections
from fractions import Fraction as Q
def sq(x):
 if x<0:return False
 return math.isqrt(x.numerator)**2==x.numerator and math.isqrt(x.denominator)**2==x.denominator
A=tuple(map(Q,('0','2829/196','8904/121','1221/4')))
B=tuple(map(Q,('1','6889/1089','4489/64','52441/441','10201')))
assert all(sq(a+b) and a+b>0 for a in A for b in B)
frames={(A,B):['explicit rational frame in the paper']}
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
 # O2989 retain first three A; eps signs [+ at a1,+ at a2,- at a3]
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
def primes(n):return [p for p in range(3,n+1,2) if all(p%d for d in range(3,math.isqrt(p)+1,2))]
def counts(B,p):
 if any(x.denominator%p==0 for x in B):return None
 roots=[(-x.numerator*pow(x.denominator,-1,p))%p for x in B]
 if len(set(roots))!=5:return None
 chi=[0]+[-1]*(p-1)
 for t in range(1,p):chi[t*t%p]=1
 d=next(x for x in range(1,p) if chi[x]==-1)
 n1=p+1+sum(math.prod(chi[(x-r)%p] for r in roots) for x in range(p))
 n2=p*p+1+(p-5)
 for y in range(1,(p+1)//2):
  t=d*y*y%p
  vals=[chi[(x*x-t)%p] for x in range(p)]
  n2+=2*sum(math.prod(vals[(x-r)%p] for r in roots) for x in range(p))
 assert (n1*n1+n2)%2==0
 nj=(n1*n1+n2)//2-p
 assert nj%16==0
 return n1,n2,nj

def deriv(f):return [Q(i)*f[i] for i in range(1,len(f))]
cnt=0;ok=0;first=None
order=sorted(frames,key=lambda ab:(sum(x.numerator.bit_length()+x.denominator.bit_length() for x in ab[0]+ab[1]),ab))
for A4,B in order:
 F=prodpoly([-b for b in B])
 for A in itertools.combinations(A4,3):
  a,b,c=A;ys=[sqrtq(ev(F,x)) for x in A]
  # repeated contact at second row, opposite sign at third
  u=ys[1];t=ev(deriv(F),b)/(2*u)
  d=(-ys[2]-u-t*(c-b))/(c-b)**2
  W=add([u],add(scale([-b,1],t),scale(mul([-b,1],[-b,1]),d)))
  R=exactdiv(sub(F,mul(W,W)),prodpoly([b,b,c]));K=rem(W,R)
  cnt+=1
  if not exterior(R,a):continue
  assert all(sq(ev(R,-v)) and ev(R,-v)>0 for v in B)
  assert rem(sub(F,mul(K,K)),R)==[0]
  z=fit(R,K,F,A,B,[ys[0],ys[1],-ys[2]])
  assert z is not None
  V,L,U,Q2,Q5=z
  assert V==[-a,1] and U==mul(V,W) and Q2==prodpoly([a,b])
  ok+=1
  if first is None:
   g=0;rec=[]
   for p in primes(251):
    ss=counts(B,p)
    if ss is None:continue
    rec.append((p,*ss));g=math.gcd(g,ss[2])
    if g in(16,32,64):break
   assert g in (16,32,64)
   first={k:[str(x) for x in z] for k,z in [('A4',A4),('A3',A),('B',B),('W',W),('R',R),('K',K),('Q2',Q2)]}
   first['rank_gcd']=g;first['rank_counts']=rec;first['source']=frames[A4,B]
print('actual triple Hermite seeds tried',cnt,'physical rank3 collision seeds',ok)
print(json.dumps(first,sort_keys=True))

# independent rational elliptic chord arithmetic on the literal triple
base=first
A=tuple(map(Q,base['A3']));B=tuple(map(Q,base['B']))
G=prodpoly([-a for a in A])
def e_add(P,Qp):
 if P is None:return Qp
 if Qp is None:return P
 x,y=P;u,v=Qp
 if x==u and y==-v:return None
 if x==u:s=ev(deriv(G),x)/(2*y)
 else:s=(v-y)/(u-x)
 X=s*s-G[2]-x-u;Y=s*(x-X)-y
 assert Y*Y==ev(G,X)
 return X,Y
def e_neg(P):return (P[0],-P[1])
Ps=[(b,sqrtq(ev(G,b))) for b in B]
# Moving one label and keeping four literal columns. Search tiny illustrative chords.
ans=None;c=0
for P in Ps[:4]:
 for sg in (-1,1):
  T=e_neg(P) if sg<0 else P
  Pnew=Ps[4]
  for n in range(1,5):
   Pnew=e_add(Pnew,T)
   if Pnew is None:continue
   b=Pnew[0];c+=1
   if b in B or not all(b+a>0 and sq(b+a) for a in A):continue
   Bb=tuple(sorted(B[:4]+(b,)))
   F=prodpoly([-v for v in Bb]);a,x,z=A;ys=[sqrtq(ev(F,v)) for v in A]
   u=ys[1];t=ev(deriv(F),x)/(2*u)
   dd=(-ys[2]-u-t*(z-x))/(z-x)**2
   W=add([u],add(scale([-x,1],t),scale(mul([-x,1],[-x,1]),dd)))
   R=exactdiv(sub(F,mul(W,W)),prodpoly([x,x,z]));K=rem(W,R)
   if not exterior(R,a):continue
   assert all(sq(ev(R,-v)) and ev(R,-v)>0 for v in Bb)
   solution=fit(R,K,F,A,Bb,[ys[0],ys[1],-ys[2]])
   assert solution is not None
   V,L,U,Q2,Q5=solution
   assert Q2==prodpoly([a,x])
   g=0;rec=[]
   for p in primes(251):
    ss=counts(Bb,p)
    if ss is None:continue
    rec.append((p,*ss));g=math.gcd(g,ss[2])
    if g in(16,32,64):break
   if g not in(16,32,64):continue
   ans={k:[str(x) for x in z] for k,z in [('A3',A),('B_before',B),('B_after',Bb),('E_addend',P),('E_new',Pnew),('R',R),('K',K),('Q2',Q2)]}
   ans['rank_gcd']=g;ans['rank_counts']=rec;ans['sign']=sg;ans['n']=n;break
  if ans:break
 if ans:break
print('moving fifth-column exact chord controls',c,'success',bool(ans))
if ans:print(json.dumps(ans,sort_keys=True))

assert ans
A=tuple(map(Q,ans['A3']));B=tuple(map(Q,ans['B_after']));R0=list(map(Q,ans['R']));K0=list(map(Q,ans['K']))
F=prodpoly([-b for b in B]);yy=[sqrtq(ev(F,a)) for a in A]
D0=(R0,K0);out=None;nc=0
for i in range(3):
 for sg in (-1,1):
  D=D0
  for n in range(1,5):
   D=addpoint(addpoint(D,A[i],sg*yy[i],F),A[i],sg*yy[i],F);nc+=1
   R,K=D
   if not exterior(R,A[0]) or sq(dsc(R)):continue
   z=fit(R,K,F,A,B,[yy[0],yy[1],-yy[2]])
   if z is None:continue
   V,L,U,Q2,Q5=z
   if not exterior(Q2,-min(B)) or sq(dsc(Q2)):continue
   if any(not ev(Q2,a) for a in A):continue
   assert all(sq(ev(R,-b)) and ev(R,-b)>0 for b in B)
   assert rem(sub(F,mul(K,K)),R)==[0] 
   assert all(sq(ev(Q2,-b)) for b in B)
   out={k:[str(x) for x in z] for k,z in [('A3',A),('B',B),('R',R),('K',K),('V',V),('L',L),('U',U),('Q2',Q2)]}
   out['i']=i;out['sign']=sg;out['n']=n;break
  if out:break
 if out:break
print('moving-frame actual residual perturbation controls',nc,'success',bool(out))
if out:print(json.dumps(out,sort_keys=True))
