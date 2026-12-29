"""Check the numerical margins in the analytic proof using rationals only."""
from fractions import Fraction as F


def check(flag):
    if not flag:
        raise ArithmeticError("margin failed")


def atan(n):
    terms=[F((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(72)]
    return sum(terms),sum(terms[:-1])


l,h=atan(5)
x,y=atan(239)
L,H=16*l-4*y,16*h-4*x
a,b=17872569142100116747518989441504411,5689015449433817447221222422292025
c,d=20533555410160514780543921870453703,6536033685556752639387611326002634
check(b*c-a*d==1 and b+d>2**113)
check(F(a,b)+F(1,2**230)<L<H<F(c,d)-F(1,2**230))
print('Farey boundaries and Machin margins passed.')
k=2**52
D=F(1,2**120)
O=D**3*k**2
check(O==F(1,2**256) and O/D==F(1,2**136))
check(2**11 * D**2*k**2<1 and 2**15*O<1)
check(2*4*128*4==4096)
check(4096+4*128<8192)
check(3*4*2**15<2**19)
check(F(1,2**116)>2*2**18*O/D+F(5,2)*2**17*O)
check(40/(1-8*D)**6<128)
check(3*8*(3*F(1,2**116)+128*D)<F(1,2**100))
check(4*F(1,2**100)+2*2**18*O<F(1,2**90))
check((105*L/512-F(1,2**90))/F('1.001')>F('.64'))
check((105*H/512+F(1,2**90))/F('.999')<F('.65'))
check(F('.499')*F('.64')**3*2/3>F('.08'))
check(F('.501')*F('.65')**3*2/3<F('.10'))
check(F('.499')*F('.64')**2/2>F('.10'))
check(F('.501')*F('.65')**2/2<F('.11'))
check(2**22*O<=F(1,2**234))
check(F('.10')*(2*k)**3*D**12<F(1,2**1075))
check(F('.10')*D**8>F(1,2**964))
print('Analytic constants passed at the extremal parameters.')
