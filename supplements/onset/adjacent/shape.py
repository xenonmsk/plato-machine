"""Directed bounds on shape torque and radial shape impulse. Python integers."""
from math import isqrt
if not __debug__: raise RuntimeError("Enable assertions")
S=10**10
N=2000
L=133*S//100
H=401*S//100
def up(a,b):
    return -(-a//b)
def ir(x):
    return isqrt(S**3//x)
def ru(x):
    return ir(x)+1
def power(x):
    return S*ir(x)//x
def high(x):
    return up(S*ru(x),x)
def level(n):
    w=min(900,150+(n-80)*18,674+(n-110)*9)
    if n<83:w=[130,160,180][n-80]
    return w*(S//1000)

class Strip:
    def __init__(self,k):
        self.k=k
        l=self.l=k*S//N
        r=self.r=(k+1)*S//N
        c=self.c=isqrt(S*S-r*r)
        self.C=isqrt(S*S-l*l)+1
        self.h=l*c//S
        h2=self.h2=S*S//4 if 2*r*r>=S*S else up(r*r*(S*S-r*r),S*S)
        self.hp=isqrt(h2)+1
        m=self.m=min(isqrt(3*h2)+1,3*S//2-3*l*l//S)
        self.b=3*S//2-up(r*r,S)
        self.g=ir(up(2*r*r,S))+2*ir(3*S//2-l*l//S)
        assert self.b>m>=0
        K=160
        self.cuts=[0]
        self.parts=K
        for i in range(1,K+1):
            d=up(m*i,K)
            d0=m*(i-1)//K
            diff=high(self.b-d)-power(self.b+d)
            eta=isqrt(3*h2-d0*d0)+1
            self.cuts.append(max(self.cuts[-1],up(eta*diff,2*S)))
    def caps(self,z):
        d=min(self.m,up((isqrt(3*self.h2)+1)*z,S))
        b=self.b
        F=ru(2*self.l*self.l//S)+ru(b-d)+ru(b+d)
        T=self.cuts[up(self.parts*d,self.m)] if d else 0
        # lower bound for -f_phi
        pr=power(up(2*self.r*self.r,S))
        G=(2*self.h*pr-self.hp*(high(b-d)+high(b+d)))//S
        G-=up((S*S-2*self.l*self.l)*d*(high(b-d)-power(b+d)),2*self.h*S*S)
        return F,T,max(0,G)
    def angle(self):
        return min(S,up(self.m*S,isqrt(3*self.h*self.h)))
    def step(self,J,Q,z):
        E=J
        for _ in range(80):
            v=up(E*S,self.h)
            w=isqrt(Q-v*v)
            angle=up(E*S**4,w*self.h**2*self.c*N)
            zz=min(S,z+up((isqrt(S*S-z*z)+1)*angle,S))
            F,T,G=self.caps(zz)
            gain=up(F*T*S**2,L*self.c*w*N)
            if J+gain<E:
                if self.k>=N//2:assert v<w
                return E,2*self.g*G*S**2//(H*self.C*N),zz
            E=J+gain+10
        raise ArithmeticError
def main():
    data={i:Strip(i) for i in range(N//20,1415)}
    print('k, initial |w| lower bound, |j| upper bound')
    for n in range(80,142):
        low=n*N//200
        high=min((n+1)*N//200,1415)
        z=data[low].angle()
        J=0;Q=level(n)**2
        for k in reversed(range(N//20,high)):
            a=data[k]
            try:
                J,incr,z=a.step(J,Q,z)
            except Exception:
                print('error',n,k,J/S,Q/S**2,z/S)
                raise
            if k<low:Q+=incr
        print(n,level(n)/S,J/S)
        assert J*100<32*S
    for k in range(N//20,2*N//5):
        a=data[k]
        F,T,G=a.caps(S)
        l=a.l
        assert a.g*G*l**3*100>=13*H*S**4,(k,'G')
        assert F*T*S**3 <= L*a.c*l*(65*S*S//100+45*l*l//10),(k,'T')
    print("small interval passed")
if __name__=='__main__':main()
