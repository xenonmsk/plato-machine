"""Numerical illustration of two-gap inversion. Not a certified calculation."""
from decimal import Decimal as D, getcontext
from math import sin, cos, tan, pi, sqrt

getcontext().prec = 60


def recover(A, g_minus, g_plus):
    """Return estimated index and fractional strip location. Masses 3/2, 1/2, 2."""
    c, b, m3, gamma, Q = 1, 5/16, 2, 1/2, 7/16
    delta = 1/A
    lam = delta**1.5
    omega = pi*lam/2
    factor = 6*m3*b*gamma*delta*lam
    def v(g):
        x = D(g)
        if x <= 0:
            raise ValueError('Positive local gap required')
        return float((3*c**4*x)**(D(1)/3))/factor
    left, right = v(g_minus), v(g_plus)

    def radial(u):
        l, h = 0., pi/2
        for i in range(180):
            m = (l+h)/2
            if (m+sin(m)*cos(m))/sqrt(8) < u:
                l = m
            else:
                h = m
        w = tan((l+h)/2)
        x = w*w
        # Return U3 and P-1 directly. Subtracting 1 loses the early-time signal.
        return 2*w*(1+x/3)/sqrt(8), (x/3+x*x/5)/(1+x/3)

    def test(s):
        u0, p0 = radial(s)
        u1, p1 = radial(s+omega)
        if not p1 > p0:
            raise ArithmeticError("Profile difference lost")
        return left/u0+right/u1 > Q*(p1-p0), (left/u0)/(left/u0+right/u1)

    # Start close to the first encounter, so s+omega is distinct from s.
    # A global bracket in unscaled double arithmetic could erase omega.
    l, h = 0., omega
    end = pi/(2*sqrt(8))-omega
    while test(h)[0]:
        l, h = h, min(h*2,(h+end)/2)
        if not l < h < end:
            raise ArithmeticError("Increase working precision")
    for i in range(85):
        s = (l+h)/2
        higher,z = test(s)
        if higher:
            l = s
        else:
            h = s
    return s/omega+0.5, z


if __name__ == '__main__':
    examples = [(16, '5.181668e-18', '7.540552e-18'),
                (2**60, '1.998653187077798914e-380', '5.396360762239122996e-379')]
    for case in examples:
        j, z = recover(*case)
        print('A = %d, j approx %.10f, nearest %d, fractional position approx %.10f'
              % (case[0], j, round(j), z))
