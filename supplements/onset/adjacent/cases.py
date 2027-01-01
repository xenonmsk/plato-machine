"""Scalar constants for the analytical end ranges."""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError
L=Q('1.33')
H=Q('4.01')
assert 2/(1+Q(201,401))>=L and 2/(1-Q(201,401))<=H
# normalized shortest u=.4, R=1
u=Q('.4')
r=Q('1.12')
assert r*r<=Q('1.5')*(1-u*u)
assert Q('1.77')**2*2*u*u>=1
assert Q('1.77')+2*r/(r*r-u*u/2)<Q('4.1')
P=Q('.24')
chi=Q('.13')-P*P
b=Q(22,7)/4*u**3*(Q('.65')+Q(9,2)*Q(3,4)*u*u)
assert b*b<P*P*chi
# end phase, at u=.05
u=Q('.05')
T=Q('3')
e=Q('.005')
assert 3*(1-u*u)>4*u*u*17**2
assert 1+2/Q('16.5') < L
assert 3*(H-1)<Q('3.01')**2
assert e*(17-T*Q('3.01')-Q('.5'))**3>2
assert (Q('.64')+e*T)**2*H-2+e < -2/T**2
print("Constants passed")
