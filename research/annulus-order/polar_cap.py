"""An analytic exclusion near the maximum of inertia. No phase samples."""
from fractions import Fraction as Q
from math import isqrt
if not __debug__:raise RuntimeError('Assertions required')
def down(r):
    assert r>0
    return Q(isqrt(r.numerator*10**26//r.denominator),10**13)
def up(r):return down(r)+Q(1,10**13)
J=Q('3.81')
lo=Q('.56');hi=Q('.83')
L=Q(20,11)
S0=Q('4.034')
B=Q(25,6)
def umin(y):return 1/up(1-y)+2/up(1+y/2)
def maximum(y):
    d2=Q(3,4)*(1-y*y)
    b=1+y/2
    return 1/down(1-y)+1/down(b-up(d2))+1/down(b+down(d2))
def check(S,T,Y,k):
    assert J<S<T<=B and hi>=Y>lo
    assert umin(Y)>2*up(T)
    m2=Q(8,11)*(T-J)/down(J)
    bottom=100
    for i in range(5600,8300):
        a,b=Q(i,10000),Q(i+1,10000)
        M=max((6*L-8)*down(J),(6-8/L)*umin(a),6*umin(a)-8*up(T))-m2
        neg=2/down(1-b)-2*(1+2*a)*down(1/(1+b/2)**3)
        f=down(J)*(M-neg/(a if neg>=0 else b))
        bottom=min(bottom,f)
    tau2=Q(11,2)*(S-J)/S**2
    arg=k*tau2
    assert 0<arg<2
    value=Y*(1-arg/2+arg**2/24)
    print(float(S),float(T),'initial upper',float(Y),'frequency lower',float(bottom),'arrival upper',float(value),'target',float(lo))
    assert bottom>k and value<lo
if __name__=='__main__':
    assert maximum(lo)<L*down(J)
    assert Q(5,1)/down(2)<L*down(J)
    check(S0,Q('4.05'),Q('.818'),Q('9.04'))
    check(Q('4.05'),B,hi,Q('8.88'))
    l=Q('.268')
    v=l*(1-l)
    assert Q(2,3)*(1-v)*(1+1/v)**2>S0*Q(20,9)**2
    assert 3*(1-l)**2 < 2*(1-v)
    print('I<4.034, lambda>0.268 and both shorter squared lengths strictly below I at every syzygy')
