"""Downstream rational audit of the annulus estimates; no orbit integration."""
from fractions import Fraction as Q
if not __debug__:raise SystemExit("assertions required")

def test(name,expr,bound):
    assert expr<bound,(name,float(expr),float(bound))
    print(f'{name:30} {float(expr):.10g} < {float(bound):.10g}')

def atan_interval(n):
    t=sum(Q((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(24))
    return t,t+Q(1,49*n**49)
def archimedes():
    a,b=atan_interval(5);c,d=atan_interval(239)
    lo=16*a-4*d;hi=16*b-4*c
    assert Q('3.141592653589793238462643383279')<lo<hi<Q('3.14159265358979323846264338328')
    return lo,hi
pl,pu=archimedes()
x=Q(1,256);d=Q('0.0217');e=Q(23,1024)*Q(33,32)
H=Q('1.58');eta=Q('.01')
a,b=Q('.979'),Q('1.021')
eps=Q(1,8192)
g=Q(2,3)*Q(33,32)**3
test('d^3',Q(2,3)*x*x,d**3)
test('h offset',pu/510+Q(1,2048),eta)
test('h',pu/2+pu/510+Q(1,2048),H)
K=1+4*eta**2/(1-eta**2/2)
A=g*b/a**3; D=b*A; L=1+eps+H*D*x**2
al=max(1/a**3-1,1-1/b**3)
assert K*al<1
Z=K*(A+L*H*D/a**3)/(1-K*al)
test('Z',Z,Q('2.32'))
test('H D',H*D,Q('1.3'))
test('L H D',L*H*D,Q('1.3'))
test('outer drift',3*g*H**2/(4*a*a),Q('1.5'))
test('L lower deficit',eps+H*D*x*x,Q('.001'))
test('|L-1| / x^2',(Z+L*H*D)/(2-Q('.001')),2)

# e denotes epsilon, x=|r|. Denominators below are evaluated at the
# worst endpoints. y=x/e, z=x^2/e^3.
y=Q('.19');z=Q('1.66')
test('x^2/e^3',Q(3,2)*Q(32,31)**3,z)
test('(x/e)^3',x*z,y**3)
l,u=1-5*x*x,1+5*x*x
j,J=1-Q('1.5')*x*x,1+Q('1.5')*x*x
m=1+2*x*x
test('frequency error / x^2',(2+5*(1+u))/l**2,13)
test('frequency osc / x^2',Q('1.3')/l**2+10*m/l**3,12)
b0=Q('.501');t0=Q('.012')
test('a/e',u/2/j,b0)
test('a',e*b0,t0)
# sum of (i+1)*a^i over same-parity i >= i0.
def tail(i):
    return (i+1)/(1-t0**2)+2*t0**2/(1-t0**2)**2
test('odd vector tail / e^5',b0**3*tail(3)/j**2,Q('.51'))
test('even vector tail / e^2',b0**2*tail(2)/j**2,Q('.76'))
test('even potential tail / e^5',2*b0**4/(1-t0**2)/j,Q('.127'))
test('osc outer momentum',H*J*Q(33,32)**3*Q('.76'),Q('1.4'))
test('outer momentum',Q(33,32)+Q('1.4')*x*e*e,Q('1.04'))
test('osc outer rate term 1',Q('1.4')/j**2,Q('1.5'))
test('osc outer rate term 2',3*Q('1.04')/j**3,Q('3.2'))
test('osc outer rate / x^2',Q('1.5')*e**2+Q('3.2')*x,Q('.02'))
test('|rateY/r-1| / e^2',Q('16.2')*y*y+Q('1.5')*x,Q('.61'))
test('outer centrifugal error',Q('1.5')*y*y+J*Q('.61')*(2+Q('.61')*e**2),Q('1.29'))
test('outer radial force error',Q('.76')+3*y*y/j**3,Q('.89'))
test('|M^3-1| / e^2',Q('2.18')/(1-Q('.89')*e**2),Q('2.2'))
test('outer radial acceleration',Q('1.29')+Q('2.2')+Q('.89')*Q(33,32)**3,Q('4.5'))
test('outer radial deviation',Q('4.5')*H**2/4,3)

# Harmonic reduction
test('|Omega-1| / e',y+13*(1+x)*x*y,Q('.2'))
test('double phase residual',Q('12.02')*H*y*y/2,Q('.344'))
test('R/rho^3 - 1',(5/j**3+Q('4.5')/j**4)*y**2,Q('.347'))
test('LR^2/rho^3 - 1',((2*u*u+5*(1+u))/j**3+Q('4.5')/j**4)*y**2,Q('.60'))
test('R^2/rho^3 - 1',(5*(1+u)/j**3+Q('4.5')/j**4)*y**2,Q('.53'))
test('radial force error',Q('.51')+Q('.347')+Q('.75')*Q('.344'),Q('1.13'))
test('torque error',Q('1.5')*Q('.944')+2*m*u*Q('.51'),Q('2.45'))
test('nonlinearity',3*5*4*y**2*z/l**4,Q('3.61'))
test('response remainder',K*(Q('1.13')+H/2*Q('2.45')+Q('3.61')),Q('6.7'))
test('inverse radius error',25*y*y*z/l,Q('1.51'))
test('outer shift',6*y*y/j,Q('.22'))
test('total residual',Q('6.7')+Q('1.51')+Q('.127')+Q('.22')+
     Q('.53')/2+Q(3,8)*Q('.344'),9)
def amplitude(w):return Q(3,8)+Q(3,4)*(1+1/w)/(4*w*w-1)
w=1-Q('.2')*e
test('amplitude slope',
     Q(3,4)*(1/(w*w*(4*w*w-1))+(1+1/w)*8*(2-w)/(4*w*w-1)**2),Q('1.75'))
assert amplitude(Q(1))==Q(7,8)
# U and normalized bounds
test('U error / e',5*x*y/l+3*x*x/j**2+u**2*e**2/(2*j**3)+Q('.127')*e**4,Q('.01'))
test('k gain',
    Q('.35')+18*e+Q('2.2')*e*(Q('.875')+Q('.35')*e+18*e**2)+Q('.75')*(1+Q('1.99')*e),
    Q('.875')*Q('1.99'))
test('0.5 e > 0.48 d',Q('.48'),Q('.5')*Q(31,32))
test('e/d-1',Q('2.2')*e**2/3,Q('.0004'))
test('1-e/d',Q('2.2')*e**2/(1+Q(31,32)+Q(31,32)**2),Q('.0005'))
test('U high',Q('2.01')*Q('1.0004'),Q('2.011'))
test('U low',Q('1.989'),Q('1.99')*Q('.9995'))
test('period upper',3*Q('2.011')/2+3*Q('2.011')**2*d/8+13*Q('1.5')*d*d*(1+Q('3.07')*d),Q('3.07'))
test('period lower',Q('2.95')+13*Q('1.5')*d*d*(1+Q('2.95')*d),3*Q('1.989')/2)
print('Uniform analytic bounds passed.')

# Use the harmonic estimate once to tighten all elementary deviations.
# r0 denotes the first-order amplitude of R, and the frequency is Omega.
test('R cosine',amplitude(w)-Q(3,8),Q('.51'))
test('R-1 per e^3',2*(Q('.51')+Q('6.7')*e*e),Q('1.04'))
# Average R from its harmonic approximation and the known value R(0)=1.
# Average L^2 from R''+R=L^2+f+(1-R^-3)(R-L^2); then use its harmonic amplitude.
test('L^2-1 per e^3',Q('.51')+2*Q('6.7')*e*e+Q('.25')+
     Q('4.74')*e*e+Q('.75')/w+H*Q('2.45')*e*e,Q('1.54'))
test('L-1 per e^3',Q('1.54')/(1+1-2*x*x),Q('.78'))
test('angular velocity X', (Q('.78')+(1+u)*Q('1.04'))/l**2,3)
test('osc angular velocity X', H*D*z/l**2+2*m*Q('1.04')/l**3,Q('4.3'))
test('double angle residual tuned',H*(Q('4.3')+Q('.02')*z)*e/2,Q('.081'))
test('relative angular velocity Y',3*e+Q('1.5')*x+Q('3.2')*y**2,Q('.2'))
test('R/rho^3 tuned',Q('1.04')*e/j**3+9*x*x/j**4,Q('.025'))
test('LR^2/rho^3 tuned', (Q('.78')*u*u+Q('1.04')*(1+u))*e/j**3+
     9*x*x/j**4,Q('.068'))
test('R^2/rho^3 tuned', Q('1.04')*(1+u)*e/j**3+9*x*x/j**4,Q('.049'))
test('revised centrifugal',3*x*x+J*Q('.2')*(2+Q('.2')*e**2),Q('.401'))
test('revised outer radial',Q('.76')+6*x*x/j**3,Q('.761'))
test('revised M^3',Q('1.162')/(1-Q('.761')*e**2),Q('1.17'))
test('radial force tuned',Q('.51')+Q('.025')+Q('.75')*Q('.081'),Q('.596'))
test('torque tuned',Q('1.5')*Q('.149')+2*m*u*Q('.51'),Q('1.25'))
test('nonlinearity tuned',3*Q('1.04')*Q('2.58')*e/l**4,Q('.187'))
test('R residual tuned',K*(Q('.596')+H/2*Q('1.25')+Q('.187')),Q('1.78'))
test('1/R remainder tuned',Q('1.04')**2*e/l,Q('.026'))
test('U residual tuned',Q('1.78')+Q('.026')+Q('.127')+Q('.22')+
     Q('.049')/2+Q(3,8)*Q('.081'),Q('2.21'))
# B(second) derivative of A; use a loose bound.
den=4*w*w-1
test('amplitude second derivative',Q(3,4)*(2/w**3/den+2/w**2*8*(2-w)/den**2+
     (1+1/w)*(8/den**2+128*(2-w)**2/den**3)),14)
test('amplitude linearization',7*Q('.2')**2+Q(19,12)*(1+x)*3*e,Q('.4'))
test('U compared to 1+2d',Q('1.04')/l+6*x*x/j + u*u/(2*j**3)+Q('.127')*e**2+
     2*Q('1.17')/(Q(31,32)*(1+Q(31,32)+Q(31,32)**2)),Q('2.5'))
test('signed thickness error',Q(2,3)*Q('1.0004')**2*(
     Q('.4') + (Q('4.42')+(Q('.875')+Q('.35')*e+Q('4.42')*e**2)*
              (Q('1.17')+(1+Q('1.17')*e**2)*Q('2.5')*e))
    ),4)
test('sign domination',(Q(2,3)**2*x*4**3),Q(19,18)**3)
print('Envelope: |(1+2d) k /r^2 -7/12 - 19r/18| < 4d^2.')

test('clock approximation sqrt',(1+Q('2.011')*d),Q('1.03')**2)
test('clock reference',(1+2*d)**3,Q('1.07')**2)
test('clock error/d^3', (Q('1.0004')**3*(Q('1.5')*Q('1.03')*Q('2.5')+3*Q('1.07')))/(1-3*e**3),8)
