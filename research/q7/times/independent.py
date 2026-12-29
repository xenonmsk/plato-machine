"""Independent rational cross-check of the analytic bounds and inverse brackets.
Uses only standard Python. No trajectory integration or precomputed angles.
The finite diagnostic checks the displayed gap intervals, not hidden digits.
"""
from fractions import Fraction as Q
from math import isqrt, comb
from decimal import Decimal as D, localcontext

import sys
if not (sys.flags.isolated and __debug__):raise SystemExit("Use python3 -IB independent.py")
def At(x,n=154):
 assert 0<x<1 and n%2==0
 lo=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n))
 return lo,lo+x**(2*n+1)/(2*n+1)
p1,p2=At(Q(1,2),160);p3,p4=At(Q(1,3),110)
L,H=4*(p1+p3),4*(p2+p4)
assert Q('3.14159')<L<H<Q('3.14160')
a,b=17872569142100116747518989441504411,5689015449433817447221222422292025
c,d=20533555410160514780543921870453703,6536033685556752639387611326002634
assert b*c-a*d==1 and b+d>2**113 and b<2**113 and d<2**113
assert L-Q(a,b)>Q(1,2**230) and Q(c,d)-H>Q(1,2**230)
print("Independent arctan(1/2)+arctan(1/3) bound and both Farey margins passed.")
# Extremes. Delta=D0 is the maximum, all other majorants monotone.
K=2**52; J=2*K-1;D0=Q(1,2**120); O=K*K*D0**3
assert O==Q(1,2**256) and O/D0==Q(1,2**136)
assert 4*H<16 and 8*16**2<=2**11 and 8*(16*K)**2*D0**2<1
assert D0*(1+Q(3,4)*2**2)<Q(1,2)
# Df <=16*delta^3, F <=2*16*4*delta^3; E'=2zz'F <=1024 delta^3.
ff=2*16*4; ee=2*4*ff*H
assert ff<=128 and ee<4096
D2=ee+4*ff
assert D2<8192 and D2*H<2**15
assert 3*2**15*H<2**19 and 2**15*O<1
# phi-prime bounded by |z|^2*|U|/|R|.
assert 4*16*16*2<=2**11
assert 2**15+2**11+2**11<=2**16
assert (1-Q(1,10)**2/2)**2>2*Q(701,1000)**2
assert Q(1,10)*(1-Q(1,10)**2/6)-2**16*O>Q(9,100)
assert 2**16/Q('.70')<2**18
assert 2**16*O+(2**18*O)**2/2<Q(1,2**200)
assert 2**19+2**18<2**20
# Torque and time.
assert 3*2**15<=2**17 and 4*2**11+2**17<2**18
assert 2**11*O+3*D0<8*D0 and 40/(1-8*D0)**6<128
dr=max(2**18*O,2**19*O/D0+Q(5,2)*2**17*O)
assert dr<Q(1,2**116) and 3*8*(3*dr+128*D0)<Q(1,2**100)
assert comb(8,4)==70 and Q(comb(8,4),2**9)==Q(35,256)
assert H/2**100+Q(3,2)*2**18*O<Q(1,2**90)
assert (4*Q(1,2**200)+2**19*O*2**11*O)<Q('.001')
sm=(105*L/512-Q(1,2**90))/Q('1.001')
sp=(105*H/512+Q(1,2**90))/Q('.999')
assert Q('.64')<sm<sp<Q('.65')
assert Q('.499') < Q(1,2)-3*Q(1,2**200)<Q(1,2)+3*Q(1,2**200)<Q('.501')
assert Q('.08')<Q(2,3)*Q('.499')*sm**3<Q(2,3)*Q('.501')*sp**3<Q('.1')
assert Q('.10')<Q('.499')*sm**2/2<Q('.501')*sp**2/2<Q('.11')
assert Q('.1')*J**3*D0**12<Q(1,2**1075) and Q(1,2**964)<Q('.1')*D0**8 and Q('.11')*J**2*D0**8<1
assert 2**22*O<=Q(1,2**234)
te=2**20*K*O
assert Q(1,2)<L/4-te and H*J/4+te<2**53
assert L/2-2*te>1
# Thus distinct windows have distinct rounded stamps, including the last binade.
print("Physical sign, extrema, subnormal and distinct-pair bounds passed.")
# For an interval V = cbrt(3G)/(15 A^(-5/2)/8) use rational bounds by cubing.
def root(y):
 scale=10**169
 def floorroot(x):
  a=0;b=1
  while b**3<=x:b*=2
  while b-a>1:
   z=(a+b)//2
   if z**3<=x:a=z
   else:b=z
  return a
 a=floorroot((y*scale**3)//1)
 lo,hi=Q(a,scale),Q(a+1,scale)
 assert lo**3<=y<hi**3
 return lo,hi
def V(A,g):
 return root(3*Q(g[0]))[0]*8*A**2*isqrt(A)/15, root(3*Q(g[1]))[1]*8*A**2*isqrt(A)/15
den=10**70
slo=Q(isqrt(2*den**2),den); shi=slo+Q(1,den)
assert slo*slo<2<shi*shi
# Solve atan(w)+w/(1+w^2)=pi*sqrt(2)*q/A^(3/2) using Decimal only to propose two rationals.
def prof(A,q):
 assert isqrt(A)**2==A
 lo=L*slo*q/(A*isqrt(A));hi=H*shi*q/(A*isqrt(A))
 with localcontext() as ctx:
  ctx.prec=82;z=D(lo.numerator)/D(lo.denominator)
  w=z/2
  for _ in range(7):
   y=w;f=D(0)
   for i in range(160):
    f+=y/(2*i+1)
    y*=-w*w
   w-=(f+w/(1+w*w)-z)*(1+w*w)**2/2
  c=int(w*10**50)
 l,r=Q(c-1,10**50),Q(c+2,10**50)
 assert 0<l<r<Q('0.60')
 assert At(l)[1]+l/(1+l*l)<lo<hi<At(r)[0]+r/(1+r*r)
 def U(x):return x+x**3/3
 def P(x):return (x**2/3+x**4/5)/(1+x**2/3)
 return (U(l)/shi,U(r)/slo),(P(l),P(r))
def checkcase(A,g1,g2,jl,jh):
 x,y=V(A,g1),V(A,g2)
 for j,sgn in ((Q(jl),1),(Q(jh),-1)):
  u,p=prof(A,j-Q(1,2));v,q=prof(A,j+Q(1,2))
  l=x[0]/u[1]+y[0]/v[1]-Q(7,16)*(q[1]-p[0])
  h=x[1]/u[0]+y[1]/v[0]-Q(7,16)*(q[0]-p[1])
  assert l<h and l*sgn>0 and h*sgn>0
  print("A",A,"j",j,"certified residual sign",sgn,"approximate range [%.10g,%.10g]"%(float(l),float(h)))
checkcase(16,('5.18166e-18','5.18168e-18'),('7.54054e-18','7.54057e-18'),'11.97','11.98')
checkcase(2**60,('1.99865e-380','1.99866e-380'),('5.39635e-379','5.39637e-379'),'.999','1.001')
print("Both inverse brackets passed using only the wider printed intervals and rational operations for all decisions.")
