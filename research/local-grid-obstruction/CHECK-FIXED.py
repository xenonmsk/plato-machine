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
# direct alternating triple R_c and full affine rank on all actual frames
counts=collections.Counter();seeds={}
for A,B in frames:
 F=prodpoly([-b for b in B])
 yy=[sqrtq(ev(F,a)) for a in A]
 W=interp(A[1:],(yy[1],-yy[2],yy[3]))
 R=exactdiv(sub(F,mul(W,W)),prodpoly(A[1:]));K=rem(W,R)
 assert exterior(R,A[1]) and all(sq(ev(R,-b)) and ev(R,-b)>0 for b in B)
 assert rem(sub(F,mul(K,K)),R)==[0]
 D=(R,K);z=fit(R,K,F,A,B,[yy[0],yy[1],-yy[2]])
 assert z is not None
 V,L,U,Q2,Q5=z
 assert V==[-A[0],1] and U==mul(V,W) and Q2==prodpoly([A[0],A[3]])
 counts[(sq(dsc(R)),sum(ev(R,a)==0 for a in A))]+=1
 seeds[(A,B)]=(F,yy,D)
print('seed affine rank, real residual, orig square eval, exact repeated-row Q2:',len(seeds),'split/tangent',dict(counts))
# small exact additions as controls only; no claim complete search
# order frames by total normalized label bit complexity, stable tie by data
order=sorted(frames,key=lambda ab:(sum(x.numerator.bit_length()+x.denominator.bit_length() for x in ab[0]+ab[1]),ab))
found=None;c=0
for A,B in order[:100]:
 F,yy,D0=seeds[A,B]
 for i in range(4):
  for sg in (-1,1):
   D=D0
   for n in range(1,5):
    D=addpoint(addpoint(D,A[i],sg*yy[i],F),A[i],sg*yy[i],F)
    c+=1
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
    # physical 3 original rows, irreducible two new rows, norm compatibility
    found={k:[str(x) for x in z] for k,z in [('A',A),('B',B),('R',R),('K',K),('V',V),('L',L),('U',U),('Q2',Q2),('Q5',Q5)]}
    found['source_ids']=frames[A,B];found['i']=i;found['sign']=sg;found['n']=n;found['seed_R']=[str(x) for x in D0[0]]
    break
   if found:break
  if found:break
 if found:break
print('controls',c,'found',bool(found))
if found:print(json.dumps(found,sort_keys=True))

def val(x,p):
 if not x:return 10**9
 n,d=abs(x.numerator),x.denominator;k=0
 while n%p==0:n//=p;k+=1
 while d%p==0:d//=p;k-=1
 return k
def ppower(p,k):return Q(p**k) if k>=0 else Q(1,p**(-k))
def unitmod(x,p,e):
 x=x/ppower(p,val(x,p));m=p**e
 return x.numerator*pow(x.denominator,-1,m)%m
def psq(x,p):
 if not x:return True
 h=val(x,p)
 if h%2:return False
 if p==2:return unitmod(x,p,3)==1
 c=unitmod(x,p,1);return pow(c,(p-1)//2,p)==1
def sqrt_mod_unit(d,p,n):
 r=unitmod(d,p,n);rr=[i for i in range(p) if (i*i-r)%p==0];m=p
 for k in range(1,n):
  mm=m*p;rr=[z+j*m for z in rr for j in range(p) if ((z+j*m)**2-r)%mm==0];m=mm
 assert rr
 return rr[0]
if found:
 Q2=list(map(Q,found['Q2']));B=list(map(Q,found['B']))
 d=dsc(Q2);good=[];split=[];errors=[]
 for p in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97):
  if not psq(d,p):continue
  split.append(p)
  for n in (16,32,64,128):
   s=val(d,p)//2
   r=sqrt_mod_unit(d,p,n)
   approx=(-Q2[1]+r*ppower(p,s))/2
   E=s+n-(2 if p==2 else 0)
   if all(val(approx+b,p)+(3 if p==2 else 1)<=E for b in B):
    ok=all(psq(approx+b,p) for b in B)
    if ok:good.append(p)
    break
  else:errors.append(p)
 print('first new real conjugate pair: Q2 split primes',split,'all five sums squares on both branches at primes',good,'precision failures',errors)
