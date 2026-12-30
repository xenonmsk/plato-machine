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

# This study exact arithmetic of all differing-mask supports. No finite-prime sieve and no height bound.
# Pairs of masks differ on selected support I, so d=2 sum +/-P_i. The two directions ±d have
# the same Mumford u, opposite v and identical rational abscissae. All signs on support up to global negation.
import hashlib,time
order=sorted(frames)
def same(D,E):return D==E
counts=collections.Counter(); good=[]; collision=[]; split_records=[]; digest=hashlib.sha256(); ctrl=0
for n,(A,B) in enumerate(order):
 F=prodpoly([-b for b in B])
 yy=[sqrtq(ev(F,a)) for a in A]
 P=[([-a,Q(1)],[y]) for a,y in zip(A,yy)]
 DP=[cantor(p,p,F) for p in P]
 for m in (1,2,3,4):
  for ids in itertools.combinations(range(4),m):
   for tails in itertools.product((-1,1),repeat=m-1):
    ss=(1,)+tails
    S=([Q(1)],[Q(0)])
    for i,sg in zip(ids,ss):
     S=cantor(S,P[i] if sg==1 else inv(P[i]),F)
    d=cantor(S,S,F)
    u,v=d
    # check alternative sum of doubles on several cases per frame, and ALL exceptional cases
    if n%23==0 or len(u)<=2 or (len(u)==3 and dsc(u)>=0 and sq(dsc(u))):
     d2=([Q(1)],[Q(0)])
     for i,sg in reversed(list(zip(ids,ss))):
      d2=cantor(d2,DP[i] if sg==1 else inv(DP[i]),F)
     assert d==d2;ctrl+=1
    counts[m,'total']+=1
    if len(u)==1:
     counts[m,'zero_difference']+=1
     collision.append([n,list(ids),list(ss)])
     rr=[]
    elif len(u)==2:
     counts[m,'degree1']+=1
     rr=[-u[0]/u[1]]
    elif len(u)==3:
     dd=dsc(u)
     if dd<0:counts[m,'negative_discriminant']+=1;rr=[]
     elif not sq(dd):counts[m,'nonsquare_discriminant']+=1;rr=[]
     elif dd==0:counts[m,'double']+=1;rr=[-u[1]/2]
     else:
      counts[m,'distinct_split']+=1;rr=[(-u[1]-sqrtq(dd))/2,(-u[1]+sqrtq(dd))/2]
    else:raise AssertionError
    rec=[n,list(ids),list(ss),list(map(str,u)),list(map(str,v))]
    digest.update((json.dumps(rec,separators=(',',':'))+'\n').encode())
    if rr:
     rdata=[]
     for x in rr:
      assert ev(v,x)**2==ev(F,x)
      cells=[x+b for b in B];paid=sum(sq(c) for c in cells);fresh=x not in A
      counts[m,'roots']+=1
      if fresh:counts[m,'fresh']+=1
      if fresh and paid==5:
       counts[m,'true_fifth']+=1
       good.append({'frame':n,'ids':list(ids),'signs':list(ss),'A':list(map(str,A)),'B':list(map(str,B)),'x':str(x),'roots':[str(sqrtq(c)) for c in cells],'u':list(map(str,u)),'v':list(map(str,v)),'source':frames[A,B]})
       print('TRUE',json.dumps(good[-1]),flush=True)
      if fresh:rdata.append([str(x),paid,all(c>0 for c in cells)])
     if rdata:split_records.append([n,list(ids),list(ss),rdata,list(map(str,u)),list(map(str,v))])
 if (n+1)%50==0:print('progress',n+1,flush=True)
print('frames',len(frames),'alternative exact sum-of-doubles controls',ctrl)
print('counts',json.dumps(sorted([str(m),key,num] for (m,key),num in counts.items())))
print('all canonical records SHA256',digest.hexdigest())
print('zero difference events',json.dumps(collision,separators=(',',':')))
print('fresh split records',json.dumps(split_records,separators=(',',':')))
print('true fifth',json.dumps(good,separators=(',',':')))

