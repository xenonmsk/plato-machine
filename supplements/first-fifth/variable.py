"""Variable polar restoring force on a single peak. Integer lower sums."""
from fractions import Fraction as Q
from math import isqrt
if not __debug__: raise RuntimeError
S=10**10
def dn(x):return x.numerator*S//x.denominator
def up(x):return -dn(-x)
def fl(x):return Q(isqrt(S*S*x.numerator//x.denominator),S)
def edge(y):return fl(1/(1-y))+Q(1,S)+2*(fl(3*(1+y))+Q(1,S))/(1+2*y)
def ir(x):return isqrt(S**3//x)
def f(x):return ir(S-x)+2*ir(S+(x+1)//2)
def hi(x):return ir(S-x)+2*ir(S+x//2)+3
def g(x):
 a=2*S+x
 return 2*((S+2*x)*2*ir((a+1)//2)-a*(ir(S-x)+1))*S//(a*x)
def ceil(a,b):return -((-a)//b)
def test(low,high,cut,n,L,grid=1000):
 b,B,c=low*S//1000,high*S//1000,cut*S//1000
 D=up(edge(Q(cut,1000))/L)+1
 assert c>S//2 and D<b and S%grid==0 and S%1000==0
 Y=c
 while f(Y)<=2*B:Y+=S//grid
 assert Y<S
 L0=dn(L);L1=up(L)
 worst=0;worstk=10**20
 for l in range(c,Y,S//grid):
  h=l+S//grid
  T=P=loss=Z=0
  for i in range(1,n+1):
   a=l-ceil((l-c)*i*i,n*n)
   d=h-((h-c)*(i-1)**2//(n*n))
   F=f(a);G=g(d)
   def K(r):
    return (2*L0*r*r+G*r*S+6*r*max(0,F*S-L1*r)-4*(2*S-L0)*B*B)//(S*S)
   assert 4*L0*D+G*S>0
   kink=min(B,max(D,F*S//L1))
   k=min(K(D),K(kink))-1024
   delta=L0*D-hi(d)*S
   if delta>0:k+=10*(S+2*d)*D*delta//(d*(2*S+d)*S)
   worstk=min(worstk,k)
   assert k>0
   m0=Z//((i-1)**2) if i>1 else 10**20
   Z+=(2*k*a*(2*i-1))//S
   m=min(m0,Z//(i*i))
   assert m>0
   dt=isqrt((4*B**4*(h-c))//(m*S*S*n*n))+1
   rate=max(0,2*S-max(L0,F*S//B))
   loss+=dt*(2*P+rate*dt)
   P+=rate*dt
   T+=dt
  worst=max(worst,loss)
 result=(b*b-D*D)//S-ceil(worst,S*S)
 print(low,high,cut,Y,D,worstk,result,flush=True)
 return result>0
rows = [(2270,2275,640),(2275,2285,640),(2285,2300,650),(2300,2325,650),
        (2325,2360,670),(2360,2400,680),(2400,2450,680),(2450,2525,710),
        (2525,2600,740),(2600,2700,760),(2700,2800,780),(2800,2900,800),
        (2900,3000,820)]
if __name__=="__main__":
    assert rows[0][0]==2270 and rows[-1][1]==3000
    assert all(x[1]==y[0] for x,y in zip(rows,rows[1:]))
    for low,high,c in rows:
        assert test(low,high,c,200 if low<2300 else 60,Q(5,3))
