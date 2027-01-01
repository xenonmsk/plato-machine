"""Reconstruct the scalar claims. Python 3.9+, stdlib. No binary floats."""
from fractions import Fraction as F
from math import isqrt
from hashlib import sha256
import sys

U = 10**15                      # denominator of scaled integers
L, H = F(20, 11), F(20, 9)
I, J, B = F(729, 400), F(381, 100), F(4034, 1000)
YDEN, YEND = 10000, 8661
PI0 = 314*U//100
W, RHO = 256, 200               # w and rho mesh denominators
if sys.argv[1:] == ["--refine"]:
    YDEN, YEND, W, RHO = 20000, 17322, 383, 320
elif sys.argv[1:]:
    raise SystemExit("usage: python3 -I scalar.py [--refine]")

def check(ok, *info):
    if not ok:
        raise ArithmeticError(info)

def ceil(a, b):
    check(b > 0)
    return -((-a)//b)

def scaledlo(x):
    return x.numerator * U // x.denominator

def scaledhi(x):
    return ceil(x.numerator * U, x.denominator)

def show(integer):
    return f"{integer//U}.{integer%U:015d}"

# Rational square root endpoints. Upper endpoint strictly above sqrt.
def lo(x):
    return F(isqrt((x.numerator * U**2)//x.denominator), U)

def hi(x):
    return lo(x) + F(1, U)

def flower(a):
    return 1/hi(1-a) + 2/hi(1+a/2)  # f0 increasing

def gbox(a, b):
    # g = (3 - 3y/2 - 33y^2/4) /
    #     ((1+y/2)^(3/2)*(1-y)*(1+2y) + (1+y/2)^3*sqrt(1-y)).
    def numerator(y):
        return 3 - 3*y/2 - 33*y*y/4
    def denominator(y, t, root):
        h = 1+y/2
        return h*root(h)*(1-t)*(1+2*y) + h**3*root(1-t)
    d, D = denominator(a,b,lo), denominator(b,a,hi)
    check(0 < d <= D)
    p, q = numerator(b), numerator(a)
    return p/(D if p >= 0 else d), q/(d if q >= 0 else D)

def lower(a, b, low2, high2):
    # Drop f <= HR. In both tasks subtract 8*(high2-R^2)/11.
    A, G = flower(a), gbox(a,b)[0]
    left = lo(low2), hi(low2)
    right = lo(high2), hi(high2)
    check(2*(6*L-F(80,11))*left[0]+G > 0)
    def value(r, s):
        c = 6*max(A,L*r)+G
        check(c > 0)
        return c*r - (80*s*s+8*high2)/11
    # Concave to the left of A/L, then increasing.
    kink = tuple(max(r, min(A/L, s)) for r,s in zip(left,right))
    return scaledlo(min(value(*left), value(*kink)))

def make_table(start, end, low2, high2):
    K = [lower(F(j,YDEN), F(j+1,YDEN), low2, high2)
         for j in range(start,end)]
    mn = min(K)
    print(f"y=[{start},{end}]/{YDEN}, R^2=[{low2},{high2}], "
          f"min K={show(mn)} at cell {start+K.index(mn)}")
    check(mn>0)
    return K

def initial():
    a = F(56,100)
    z = lo(3*(1-a*a))/2
    Z = hi(3*(1-a*a))/2
    left = 5/lo(F(2))
    right = L*lo(J)
    f = 1/lo(1-a)+1/lo(1+a/2+z)+1/lo(1+a/2-Z)
    check(max(left,f) < right)
    print("J0 tests, lower gaps:", show(scaledlo(right-left)), show(scaledlo(right-f)))
    for S,T,Y in [(B,F(405,100),F(82,100)),(F(405,100),F(25,6),F(83,100))]:
        k = 9
        K = make_table(56*YDEN//100,83*YDEN//100,J,T)
        check(min(K) >= k*U)
        x2 = F(11,2)*k*(S-J)/(S*S)
        check(0<x2<1)
        cosine = 1-x2/2+x2*x2/24
        gap = flower(Y)-2*hi(T)
        check(Y<=F(83,100) and gap>0 and Y*cosine<a)
        print(f"S=[{S},{T}], Y={Y}, k={k}, f0 gap lower={show(scaledlo(gap))}, "
              f"Y cos upper={show(scaledhi(Y*cosine))}")
    t = F(268,1000)
    s = t*(1-t)
    gap = 2*(1-s)*(1+1/s)**2/3 - B*H**2
    a, b = 3*t*t/(2*(1-s)),3*(1-t)**2/(2*(1-s))
    check(gap>0 and 1-F(YEND,YDEN)<a<b<1)
    print(f"s tests, exact gap={gap}, inner fractions={a}, {b}")

def control_points():
    for a,r,S,target in [(F(701,1000),F(1952,1000),F(405,100),F(93,10)),
                         (F(42,100),F(1722,1000),B,F(85,10))]:
        fhi = 1/lo(1-a)+2/lo(1+a/2)
        check(L*r<flower(a)<=fhi<H*r)
        check((J if S!=B else I) < r*r < S)
        p2 = 8*(S-r*r)/11
        check(p2 < 8*(r*r-I)/9)
        value = r*(6*fhi+gbox(a,a)[1]-8*r)-p2
        check(value<target)
        print(f"negative control, y={a}, R={r}, z=0, upper={show(scaledhi(value))} rejects {target}")

# From here on arguments of f, energy, D/w^2 and angle are scaled integers.
def cosup(x):
    # upper bound on cos(x/U), 0<=x/U<=1.57, degree 8
    check(0 <= 2*x <= PI0)
    t, b = x*x, U*U
    v = (((t - 56*b)*t + 1680*b*b)*t - 20160*b**3)*t + 40320*b**4
    return min(U,ceil(v*U,40320*b**4))

ECAP = scaledhi(8*B*(H-1))

def energy(a,b,z):
    # y in [a,b]/U, |cos| <= z/U. Evaluate f at z/U by monotonicity.
    check(0 <= z <= U)
    v = z*isqrt(3*(U*U-b*b))//(2*U)
    V = ceil(z*(1+isqrt(3*(U*U-a*a))),2*U)
    h = U + a//2
    if h <= V:
        return ECAP
    def inv(t):
        return ceil(U*U,isqrt(t*U))
    f = inv(U-b)+inv(h+v)+inv(h-V)
    return min(ECAP,ceil(2*f*f,U))

def compare(K,r,R, cap_only=False):
    # One closed rho strip [r,R]/U, including both endpoints.
    w2 = W*W
    mass = theta = 0
    dw = U//YDEN
    for i in range(W):
        l, h = i*i,(i+1)**2
        a = r*(w2-h)//w2
        b = ceil(R*(w2-l),w2)
        check(0 <= a <= b <= YEND*dw and a < YEND*dw)
        k = min(K[a//dw : min(YEND,b//dw+1)])
        # D lower endpoint mass/(U*W^4); at 0 only the right quotient is needed.
        mass1 = mass + k*(h-l)*(2*w2-l-h)
        m = mass1//(h*w2)
        if i:
            m = min(m,mass//(l*w2))
        check(m>0)
        mass = mass1
        subtract = r*r*l*U**3//(w2*(U*U-a*a)**2)
        def delta(e):
            plus = ceil(e*U**3,m*(U*U-b*b))
            return ceil(2*(1+isqrt(U*max(0,plus-subtract))),W)
        rough = delta(ECAP)
        if cap_only:
            theta += rough
        else:
            x = max(0,min(theta,PI0-theta-rough))
            theta += delta(energy(a,b,cosup(x)))
        if theta >= PI0:
            return theta, i+1
    return theta,W

def main():
    check(U%YDEN==U%RHO==0)
    print("Python",sys.version.split()[0], "scale",U)
    # atan(1/2)+atan(1/3)=pi/4, using alternating lower sums.
    pi_lower = 4*sum(F((-1)**i,(2*i+1)*v**(2*i+1))
                     for i in range(4) for v in (2,3))
    check(pi_lower>F(PI0,U))
    print("pi lower",pi_lower)
    initial()
    control_points()
    K = make_table(0,YEND,I,B)
    print("K sha256 (decimal scaled integers, one per line, LF)",
          sha256(''.join(f'{k}\n' for k in K).encode('ascii')).hexdigest())
    end = U*YEND//YDEN
    den = U//RHO
    bounds = []
    for r in range(0,end,den):
        R = min(end,r+den)
        t,n = compare(K,r,R)
        check(n==W and t<PI0,"no proof",show(r),show(R),show(t),n)
        bounds.append((t,r,R))
    t,r,R = max(bounds)
    print(f"{len(bounds)} closed rho strips /{RHO}, {W} steps, "
          f"max bound={show(t)} on [{show(r)},{show(R)}], "
          f"gap to 3.14 >= {show(PI0-t)}")
    print("strips sha256 (scaled r,R,bound space separated, LF)",
          sha256(''.join(f'{r} {R} {t}\n' for t,r,R in bounds).encode('ascii')).hexdigest())
    dt,n = compare(K,r,R,True)
    check(dt>=PI0)
    print(f"negative control, cap alone fails at step {n}, computed upper {show(dt)}")
    print("PASS scalar inequalities")
if __name__=="__main__":
    main()
