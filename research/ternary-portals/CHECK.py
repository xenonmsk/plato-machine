"""Finite arithmetic controls only; no test assumes rootedness of general rays."""
N=100000
p=[0]*(N*8+1);p[1]=1
for i in range(2,len(p)):
 if p[i]==0:
  for j in range(i,len(p),i):p[j]=i
# outside sieve range used only for a few products; exact trial division fallback.
def P(n):
 if n<len(p):return p[n]
 x=n;r=1;d=2
 while d*d<=x:
  while x%d==0:r=d;x//=d
  d+=1
 return max(r,x)
def T(n):return n+n//P(n)+1
def E(n):
 if n==1:return 0
 r=P(n);m=n//r
 return E(m)+(0 if r==2 else 1 if r==3 else E(r+1))
def safe(n):
 q=T(n)-1;x=q;strong=False
 while x>1:
  r=P(x);strong|=r>=7 and r%4==3;x//=r
 return (q%4==0 or strong) and (P(n)%4==3 or n%12!=1)
def hub(n):return n>1 and n%4==1 and n%9 in(3,6)
a=b=c=d=0
for n in range(3,N):
 q=T(n)-1
 for k in range(1,5):assert T((2**k)*n)==2**k*q+1;a+=1
 if q%3:
  ks=(1,3) if q%3==1 else (2,4)
  assert any(hub(T(2**k*n)) for k in ks);b+=1
 if n%2==0:continue
 x=n
 for _ in range(2):
  if safe(x):break
  x=T(x)
 assert safe(x) and 25*x<=36*n+55;c+=1
 if E(n)==0:
  assert any(hub(T(k*n)) for k in (4,16))
  if safe(n):
   y=T(n)
   if not safe(y):
    z=T(y);assert y%3==0 and safe(z)
    if E(z)==0:assert T(y//3)==(z+2)//3;d+=1
print('literal dilation',a,'hub guards',b,'first-safe starts',c,'E0-to-E0 affine portal controls',d)
