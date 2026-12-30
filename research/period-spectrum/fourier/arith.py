"""Integer root and alternating arctangent bounds."""
from math import gcd,isqrt
from fractions import Fraction as Q

if not __debug__:
    raise ValueError('assertions required')

# Return floor(x^(1/3)), for x a positive integer.
def root3(x):
    assert x>0
    y=1<<((x.bit_length()+2)//3)
    while True:
        z=(2*y+x//(y*y))//3
        if z>=y:
            assert y**3<=x<(y+1)**3
            return y
        y=z

def atan(x,n=30):
    assert n%2==0 and n>0 and x>1
    a=sum(Q((-1)**j,(2*j+1)*x**(2*j+1)) for j in range(n))
    return a,a+Q(1,(2*n+1)*x**(2*n+1))
