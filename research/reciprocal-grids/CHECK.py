"""Public finite controls, not evidence that an unrestricted 5x5 array exists.
Data: first compact 4x6 on the cited Thomas Egense page, credit Urpala/Stiller.
Requires SymPy. All arithmetic exact.
"""
from itertools import combinations, product
from math import isqrt
import sympy as S
X=S.Symbol('X'); v,l1,l0=S.symbols('v l1 l0')
def sq(x):
    z=S.Rational(x)
    return z>=0 and isqrt(int(z.p))**2==z.p and isqrt(int(z.q))**2==z.q
def pol(ys):return S.Poly(S.prod(X-y for y in ys),X,domain=S.QQ)
A=[r*r-1899**2 for r in [1899,42156,140884,473004]]
B=[r*r for r in [1899,17613,59373,69837,80109,1279251]]
assert all(sq(a+b) for a in A for b in B)
nframe=nmask=nsys=nsplit=0
Q4=pol(A)
for cols in combinations(B,5):
    nframe+=1; F=pol([-b for b in cols]); ys=[S.sqrt(F.eval(a)) for a in A]
    for bits in product([1,-1],repeat=3):
        sign=(1,)+bits;nmask+=1
        U0=S.Poly(S.interpolate([(a,e*y) for a,e,y in zip(A,sign,ys)],X),X,domain=S.QQ)
        C,rem=(F-U0**2).div(Q4);assert rem.is_zero and U0.degree()==3
        c=U0.LC(); R=C.mul_ground(-1/c**2); assert R.degree()==2 and R.LC()==1
        if S.discriminant(R.as_expr(),X)>0 and sq(S.discriminant(R.as_expr(),X)): nsplit+=1
        for b in cols: assert sq(R.eval(-b)) and R.eval(-b)>0
        for mask in product([1,-1],repeat=4):
            eq=[]
            for a,e in zip(A,mask):
                ra=R.eval(a);ua=U0.eval(a);la=c*a*a+l1*a+l0
                eq.append(ra*la-(1-e)*(a-v)*ua if ra else (a-v if e==1 else la))
            M,z=S.linear_eq_to_matrix(eq,(v,l1,l0));nsys+=1
            assert M.rank()<M.row_join(z).rank(), (cols,sign,mask)
    # Genuine zero-corner product-only control: old four rows and shifted
    # columns remain paid; add the zero row, whose product is zero. No full grid.
    shift=min(cols); a5=[S.Integer(0)]+[S.Integer(a+shift) for a in A];b5=[S.Integer(b-shift) for b in cols]
    Fz=pol([-b for b in b5]);Qz=pol(a5); y=[S.sqrt(Fz.eval(a)) for a in a5]
    w=[yi/abs(Qz.diff().eval(a)) for a,yi in zip(a5,y)];vv=sum(wi*a for wi,a in zip(w,a5))/sum(w);V=pol([vv])
    Uz=S.Poly(S.interpolate([(a,(-1)**i*yi*(a-vv)) for i,(a,yi) in enumerate(zip(a5,y))],X),X,domain=S.QQ)
    Rz,rz=(Fz*V**2-Uz**2).div(Qz);assert rz.is_zero and Uz.degree()==3 and Rz.degree()==2
    assert Fz.diff().eval(0)*V.eval(0)**2==Qz.diff().eval(0)*Rz.eval(0)
    assert Rz.eval(0)>0 and S.discriminant(Rz.as_expr(),X)>0 and Rz.nth(1)<0
    assert not all(sq(Rz.eval(-b)) for b in b5)
# Algebra on split and nonsplit quadratic algebras. Choose product to satisfy
# the scalar criterion, not to assert the quintic has rational physical roots.
nrec=0
for d in [S.Rational(1),S.Rational(2),S.Rational(3),S.Rational(4)]:
    for branch in [S.Integer(1),d]:
        ts=[S.Integer(3),S.Integer(4),S.Integer(5),S.Integer(6)];t=branch*100**2/(2*S.prod(ts));assert t>S.sqrt(d) and t not in ts
        ts+=[t];m=S.Rational(-7,3);R=S.Poly((X-m)**2-d,X,domain=S.QQ);F=pol([m-(t+d/t)/2 for t in ts]);P=S.Poly(S.prod(t+X-m for t in ts),X,domain=S.QQ)
        z=32*S.prod(ts);den=S.Poly(S.sqrt(z),X) if sq(z) else S.Poly(S.sqrt(z/d)*(X-m),X)
        K=(P*S.invert(den,R)).rem(R);assert (K**2-F).rem(R).is_zero
        V=pol([S.Rational(3,7)]);U=(V*K).rem(R)+R*S.Poly(2*X+3,X);Q,e=(F*V**2-U**2).div(R);assert e.is_zero and Q.degree()==5 and Q.LC()==1;nrec+=1
print('public exact frames',nframe,'signed masks',nmask,'affine systems',nsys,'distinct rational split',nsplit)
print('shared-zero product-only controls',nframe,'reciprocal algebra',nrec,'PASS')
