"""Upper bounds for the two uniform balls. All inputs must be rational."""
from fractions import Fraction as Q
def bounds(d,r,U,W,c=Q(1)):
 a=1-r; l=2*a
 K=(l*l+2*l+3)/(l*l*(l*l-1)); H=1/(l*(l-2*r))
 u=c*U*d**3; w=W*d*d; z=d/2*(1+u)
 g=lambda x:1/(1-x)**2
 gp=lambda x:2/(1-x)**3
 N=lambda x:g(x)-1-2*x
 odd=(g(w+z)-g(w-z))/2
 even=(g(w+z)+g(w-z))/2-1-2*w
 dx=(gp(w+z)+gp(w-z))/2;dy=(gp(w+z)-gp(w-z))/2
 om=1/Q(3)+H*(1+c/2)*d**3
 C=K*((gp(u)-2)*u+c*d*d*(dx*d*u/2+dy*w))/u
 F=om*(dy*d*u/2+(dx-2)*w)/w
 err=K*(N(u)+c*d*d*(odd-d))/(c*d**3)
 v=H*(1+c/2)*d**3*even
 rem=(u*u/(1-u)+2*c*d*(v+w*w/(1-w)+z*z/(1-w)/((1-w)**2-z*z)-d*d/4))/(c*d**3)+err
 A=lambda a:Q(3,4)*(1+1/a)/(4*a*a-1)
 amp=Q(3,8)+A(a)
 B=Q(3,16)/a**2+A(a)/a
 Rrad=(l*l+2*l)/(l*l+2*l+3)
 G=w*w/(1-w)+z*z/((1-w)*((1-w)**2-z*z))-d*d/4
 mean=(err*d**3/(3*K)+u*u/(c*(1-u))+2*d*(G+(even-Q(3,4)*d*d)/3))/d**5
 osc=(rem-err*(1-Rrad))/d**2
 e=err/K
 return [B+Q(1,12)+err,om*even/d**2-Q(3,16),C,F,e,err,mean,osc,
         2*K*(1+e),2*H*(1+c/2)*even/d**2,amp]


def test():
    # d upper, frequency cap, inner/outer ball factors, surrogate mass for bounds.
    rows=[('.19','1/10','1.23','.0875','1'),('.27','1/6','2.4','.15','1')]
    for i,row in enumerate(rows):
        d,r,U,W,c=map(Q,row)
        assert (2+(c))*d**3>=2*r*r
        out=bounds(d,r,U,W,c)
        p,q,s,t,e,err,J,R,Du,Dw,A=out
        print('AB'[i], 'strict uppers in millionths',*(x.numerator*10**6//x.denominator+1 for x in out))
        ceilings=[[1194,78,91,97,69,2093,2754,2898,819],
                  [2373,123,649,308,491,6323,11415,5502,1208]][i]
        assert all(1000*x<y for x,y in zip([p,q,s,t,e,J,R,Du,Dw],ceilings,strict=True))
        assert p<U and q<W and max(s,t)<(Q('.11') if i==0 else Q('.65'))
        assert J<[Q('2.1'),9][i] and R<[Q('2.8'),12][i]
        assert e<Q('.50') and Du<6 and Dw<2
        assert W*d*d+d/2*(1+U*c*d**3)<Q('.16')
        assert U*c*d**3<Q('.05') and W*d*d<Q('.012')
        assert Du*c*d**3/(1-U*c*d**3)+Dw*d**5/(1-W*d*d)<Q('.14')
        assert [Q("4.9"),21][i]*d**4+A*d**2<2 # V>1
        if i==1:
            assert A+12*d*d<Q("2.25")
        else:
            assert A+Q("2.8")*d*d<Q("1.19")
            # Opposite sign comparison. M0 >= 1, C+ and C- < 1.1.
            m=Q('2.8') if i==0 else Q('3.5')
            j=Q('2.1') if i==0 else Q(3)
            assert A<Q('1.1')
            assert (2*m+Q('2.2')*j*c*d**3)**2*d<Q(19,6)**2
    # Sharp upper thickness in A: A(r) <= .875+2.07*r by convexity.
    d=Q('.19')
    assert bounds(d,Q('.1'),Q('1.23'),Q('.0875'))[-1]<Q(7,8)+Q('2.07')/10
    assert (Q('2.07')**2*Q(3,2)*d)<(Q(7,8)*Q('1.95')-Q('2.8')*d)**2
    assert Q('1.19')*d**2+Q('2.1')*d**4<Q('.05')
    # Quantitative separation of signs via the k=-2 force coefficient.
    # Row norm of -L for j=2 <= (2a)^2+2(2a)+3<14, forcing >= .25.
    assert (Q(7,3)**2+2*Q(7,3)+3)<14
    assert Q(1,3)*(2*Q(1,4)/14)**2>Q(1,2500)
    assert 3*Q(4,9)/(2500*6366**4)>Q(1,10**19)
    # Additional bridge to the signed Neumann certificate.
    # h/(pi/2a) = x0^(-3/2); V=x0^(3/2)(1+a Im u'/x0);
    # W=x0^(3/2)(1+a Im w'/(r y0)); M=x0/y0.
    d=Q('.022'); r=Q(1,256)
    assert d**3>=2*r*r/3
    u=Q('1.23')*d**3; w=Q('.0875')*d*d
    assert (1+u)/(1-w)<1+Q(1,32) and (1-u)/(1+w)>1-Q(1,32)
    for sign in (-1,1):
        inner=(1+sign*u)**3
        j=1+sign*(1+r)*6*d**3/(1-u)
        v=1+sign*(1+r)*2*d**3/(1-w) # d^5/r <= d^3
        assert sign*(inner*j**2-(1+sign*Q(1,8192))**2)<0
        assert sign*(inner*v**2-(1+sign*Q(1,32))**2)<0
        assert sign*(1/inner-(1-sign*Q(1,4096))**2)>0
    print('Inclusion, contraction, angular lifts, thickness, gap and shooting-box checks passed.')



def applications():
    from math import gcd
    p=Q(355,113)
    d=Q('.27')
    assert 1+2*d+d**3/12+9*d**5<Q('1.555')
    assert Q('1.555')**3*(p*3248)**2<20000**2
    assert sum(gcd(m,2707)==1 for m in range(1,2707//5+1))==541
    d=Q('.0105')
    assert all(gcd(m,6113)==1 for m in range(1,9))
    assert 7*Q(8,6121)**2/12<Q(1,10**6) and 2*Q(8,6121)**2/3<d**3
    assert 1+2*d+d**3/12+Q('2.1')*d**5<Q('1.022')
    assert Q('1.022')**3*(p*6121)**2<20000**2
    d=Q('.27')
    assert (1+d**3/12)**2+Q('.05')**2+7*d**3*Q('.05')<Q('1.013')
    assert Q(4,3)*Q(7,6)*2*d**3*Q('.012')<Q('.001')
    assert Q('1.58')**3<4 and 2*Q('1.58')*Q('.988')**2>Q('3.084')

    l=2*(1-Q(1,256))
    assert (l*l+2*l+3)/(l*l*(l*l-1))<2
