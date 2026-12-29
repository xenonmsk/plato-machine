"""Exact numerical margins for the strengthened clock lemma."""
from fractions import Fraction as F


def ck(x):
    if not x:
        raise ArithmeticError('clock margin')


d=F(1,2**120)
k=2**52
r=F('.99')
a=F('1.01')
b=F('1.03')
ck(k*k*d<=F(1,2**16))
ck(1-d*d/32-b*d>r)
ck(2/r**3<3 and 24/r**4<32)
ck(a*a < b and 2*3*b<8 and 32*b*b<35)
ck(8*(16*k)**2*d<=F(1,32))
ck((a+1)/2<2)
# |(1-2a)(1+a)^(-5/2)-1|<=4.5a from the derivative on [0,9d^2/16].
ck(9*F(9,16)<6)
ck(2*(6+32*(F(1,32)+2*d))+6<24)
ck(16+2*F(35,32)+6<25)
ck(1+25*d*d<2)
ck((2*a+a*b*8)/2<6)
ck((a*a+a+1)/2<F('1.6'))
ck((25*a+F(1,2)+F('1.6')*8+24)/2<32)
ck(576*k*d<1)
ck(2**56*k**4*d**4<1)
ck(257*F(22,7)+1<1024)
ck(2**12*k*k*d**5/(2*k-1)<F(1,2**500))
ck(2**12*k*k*d**2/(2*k-1)<F(1,2**175))
print('Improved clock margins passed.')
