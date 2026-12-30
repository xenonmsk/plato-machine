#!/usr/bin/env python3
"""Exact integer controls for sparse portal gates. Run: python3 -B CHECK.py
No MR/heuristic primality. Full trial factorization for high fixed witnesses.
Finite census and controls are not a proof of any universal open hypothesis."""
from array import array
from functools import lru_cache
from math import isqrt,gcd
import json
N=4_000_000
P=array('I',[0])*(N+2); P[1]=1
pr=[]
for p in range(2,N+2):
 if P[p]==0:
  pr.append(p)
  for j in range(p,N+2,p):P[j]=p
S=bytearray(N+2); K=array('H',[0])*(N+2); E=array('H',[0])*(N+2)
K[2]=1;E[3]=1
def strong(p):return p>=7 and p%4==3
for n in range(2,N+1):
 p=P[n];S[n]=strong(p) or S[n//p]
 if n<=3:continue
 if p<n:K[n]=K[p]+K[n//p];E[n]=E[p]+E[n//p]
 else:
  a=n+1
  while a>1:
   q=P[a];K[n]+=K[q];E[n]+=E[q];a//=q
checks=0
def C(b):
 global checks
 assert b
 checks+=1
@lru_cache(maxsize=100000)
def factor(n):
 assert n>=1
 if n<=N+1:
  out=[]
  while n>1:
   p=P[n];out.append(p);n//=p
  return tuple(sorted(out))
 assert isqrt(n)<N
 out=[]
 for p in pr:
  if p*p>n:break
  while n%p==0:
   out.append(p);n//=p
  if n==1:break
 if n>1:out.append(n)
 return tuple(out)
def gp(n):return P[n] if n<=N+1 else factor(n)[-1]
def T(n):return n+n//gp(n)+1
def ns(n):return S[n] if n<=N else any(strong(p) for p in factor(n))
def safe(n):
 assert n>1 and n%2
 p=gp(n);q=T(n)-1
 return (q%4==0 or ns(q)) and (p%4==3 or n%12!=1)
@lru_cache(maxsize=100000)
def rank(n):
 if n<=N:return K[n],E[n]
 if gp(n)==n:return rank(n+1)
 k=e=0
 for p in factor(n):
  a,b=rank(p);k+=a;e+=b
 return k,e
def h(n):a,b=rank(n);return a+2*b
def firstsafe(n):
 i=0
 while not safe(n):n=T(n);i+=1
 return n,i
def nextsafe(n):return firstsafe(T(n))[0]
def firstportal(y):
 a=T(y)
 while 25*a<96*y+182:
  if not a%3:return a
  a=T(a)
 return None
def cross(t,u):
 a=t;j=0;qs=[]
 while a<u:
  qs.append(gp(a));b=T(a);C(b>=a+2 and b%2);a=b;j+=1
 return a,j,qs
def price(z,p,d,j):
 # capped recurrence gives exact same >= threshold without giant integers.
 B=p
 for i in range(j):
  B=min(z,(4*j+1)*B*B)
  if B==z:break
 return z<=4*d*(j+1)*B
# explicit least-n base, independent clocks with root ray
base=[];L=[];a=1
while a<=1000:L.append(a);a=T(a)
idx={x:i for i,x in enumerate(L)}
for n in range(1,37,2):
 a=n;j=0
 while a not in idx and a<=1000:a=T(a);j+=1
 C(a in idx);base.append([n,a,j,idx[a]])
C(safe(11) and T(11)==13 and T(13)==15 and 15<22 and 11%3 and 13%3)
anchor=0;max_num=0;max_den=1;exposure=[];safe_count=0;maxj=0
for x in range(3,1_000_000,2):
 if not safe(x):continue
 safe_count+=1
 a=x;j=0
 while a<2*x and a%3:a=T(a);j+=1
 if a>=2*x:anchor+=1
 if a*max_den>max_num*x:max_num,max_den=a,x;exposure=[x,a,j]
 maxj=max(maxj,j)
 # check S2 subset S*: never an immediate portal if candidate
 if a>=2*x:C(x%3!=0 and T(x)<2*x and T(x)%3!=0 and rank(x)[1]>0)
portal={"pair":0,"none_before_bound":0,"good":0,"failed":0,"zero_extra":0,"gates_pow2":0,"max_gap":0,"first_bad":None}
for y in range(9,200_000,6):
 y2=firstportal(y)
 if y2 is None:portal["none_before_bound"]+=1;continue
 portal["pair"]+=1
 C(y%3==0 and y2%3==0 and 25*y2<96*y+182 and T(y)%3==1)
 k=y//3;t=T(k);u=y2//3
 C(gp(k)==gp(y) and 3*t-2==T(y) and t<=u and (u-t)%2==0)
 end,j,qs=cross(t,u);C(j<=(u-t)//2)
 if end==u:portal["good"]+=1
 else:
  portal["failed"]+=1
  if portal["first_bad"] is None:portal["first_bad"]=[y,y2,k,t,u,end,j]
 if t==u:portal["zero_extra"]+=1
 portal["max_gap"]=max(portal["max_gap"],u-t)
 a,b=h(y),h(y2);portal["gates_pow2"]+=any(a<2**i<=b for i in range(20))
# 20 distinct discovered true y,z pairs, independently exact factorization/all arrows
triples=[
([1183,1267],1275,1351),([5971],5979,5983),([149659],149763,149767),
([302407],302415,302431),([586651],586665,586711),
([19679563,19680313],19680417,19680427),([626216731],626216739,626216863),
([955694503,955794283],955795947,955795999),
([3181583377,3181587703,3181588081],3181588425,3181588651),
([6270212431],6270406815,6270411031),
([14862423583,14862423919],14862423927,14862424591),
([16816572007],16816572009,16816572019),
([17268119491],17268119499,17268119503),
([18596544247],18596544345,18596582911),
([27092886331],27092886339,27092886343),
([49921825039],49921825143,49921835047),
([59698821439],59698823223,59698825291),
([72922526971],72922526979,72922527103),
([74109075487],74109075489,74109447559),
([99586678891],99586678899,99586678903)]
rows=[];ties=rises=declines=extensions=0
for xs,y,z in triples:
 for x in xs:
  C(safe(x) and rank(x)[1]==0 and T(x)==y and not safe(y) and y%3==0 and rank(y-1)[1]==0 and T(y)==z and safe(z) and rank(z)[1]==0)
  C(rank(x)[0]==rank(y-1)[0])
 k=y//3;t=T(k);p=gp(z);c=z//p;y2=T(z);u=y2//3
 C(y2%3==0 and t==(z+2)//3 and u==t+(c-1)//3 and c%6==1)
 C((u-t)*p<t)
 end,j,qs=cross(t,u)
 if end==u and j>0:
  C(all(q>p for q in qs));C(price(z,p,3,j))
 if c==1:C(t==u and end==u and j==0)
 nxt=nextsafe(z);e_next=rank(nxt)[1]
 extensions+=e_next==0
 delta=rank(z)[0]-rank(xs[0])[0]
 ties+=delta==0;rises+=delta>0;declines+=delta<0
 rows.append(dict(xs=xs,y=y,z=z,Kx=rank(xs[0])[0],Kz=rank(z)[0],c=c,t=t,k_next=u,carry=(end==u),extra=j,stop=end,next_safe=nxt,E_next=e_next))
# independently exact known rise shield
x,y,z=6270212431,6270406815,6270411031
a,b=6267603593,6270402881
C(safe(a) and rank(a)[1]>0 and T(a)==b and T(b)==z)
# actual 3->3 failed finite carry, cross-divisor finite success
y,z,y2=302415,302431,302625
C(T(y)==z and T(z)==y2 and not safe(y) and not safe(y2) and rank(z)[1]==0)
C((y//gp(y))%5==0 and (y2//gp(y2))%3==0)
t=T(y//3);u=y2//3;end,j,qs=cross(t,u);C(t==100811 and u==100875 and end==100887 and j==2)
end2,j2,qs2=cross(y//5,y2//3);C(end2==u and j2==210)
var_control=[y,z,y2,t,u,end,y//5,j2]
# common divisor exactly c+2 yields direct same-divisor one-step
y,z,y2,d=10161,10171,10179,9
C(T(y)==z and T(z)==y2 and rank(z)[1]==0 and d==z//gp(z)+2)
C((y//gp(y))%d==0 and (y2//gp(y2))%d==0 and T(y//d)==y2//d)
C(gcd(y//gp(y),y2//gp(y2))%(d)==0)
direct_control=[y,z,y2,y//d,y2//d]
print(json.dumps(dict(checks=checks,base=base,anchor_cut=999999,safe_count=safe_count,S2_count=anchor,max_exposure=exposure,max_clock=maxj,portal=portal,returns=rows,return_count=len(rows),rise_count=rises,decline_count=declines,tie_count=ties,observed_two_return_extensions=extensions,known_shield=[a,b,6270411031],variable=var_control,direct=direct_control),sort_keys=True,indent=2))
