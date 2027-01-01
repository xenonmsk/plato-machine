"""Independent integer grid comparison. Uses the proposed initial speed levels."""
import math
from collections import Counter
if not __debug__: raise RuntimeError("assertions required")
S=12*10**11
L=133*S//100
H=401*S//100
N=3200              # exact normalized shortest side strips 1/N
A=128               # cosine grid
assert S%N==0 and S%A==0 and N%400==0
root=math.isqrt
def ceil(a,b):
    return -((-a)//b)
def inv(t): return root(S**3//t)
def inv_up(t): return inv(t)+1
def force(t): return root(S**5//t**3)
def force_up(t): return force(t)+1
def start(k):
    # k/400 <= u <= (k+1)/400
    i=k//2
    table={80:130,81:160,82:180}
    return table.get(i,min(18*i-1290,9*i-316,900))*(S//1000)

class Cell:
    def __init__(self,k):
        lo,hi=self.lo,self.hi=k*S//N,(k+1)*S//N
        c=self.c=root(S*S-hi*hi)
        self.C=root(S*S-lo*lo)+1
        self.h=lo*c//S
        hh_upper=ceil(hi*hi*(S*S-hi*hi),S*S) if hi*hi*2<S*S else S*S//4
        self.diam=root(3*hh_upper)+1
        self.b=3*S//2-ceil(hi*hi,S)
        self.d=min(self.diam,3*S//2-3*lo*lo//S)
        self.limit=min(S,ceil(self.d*S,root(3*self.h*self.h)))
        self.g=max(3*S,inv(ceil(2*hi*hi,S))+2*inv(3*S//2-lo*lo//S))
        self.base=force(ceil(2*hi*hi,S))
        self.head=inv_up(2*lo*lo//S)
        assert 0<self.h and 0<self.d<self.b
        self.torque=[0]
        for j in range(A):
            # x=|cos(theta)| in [j/A,(j+1)/A]
            d=min(self.d,ceil((j+1)*self.diam,A))
            diff=force_up(self.b-d)-force(self.b+d)
            eta=ceil(self.diam*(root((A*A-j*j)*S*S)+1),A*S)
            self.torque.append(max(self.torque[-1],ceil(eta*diff,2*S)))
    def bounds(self,x):
        d=min(self.d,ceil(x*self.diam,S))
        f=self.head+inv_up(self.b-d)+inv_up(self.b+d)
        vl=force_up(self.b-d)
        vh=force_up(self.b+d)
        # h times a nonnegative difference minus second term
        g0=self.h*max(0,2*self.base-vl-vh)//S
        g1=ceil((S*S-2*self.lo**2)*d*(vl-force(self.b+d)),2*S*S*self.h)
        return f,max(g0-g1,0),self.torque[ceil(A*x,S)]
    def walk(self,j0,x0,q):
        # q expressed at S^2, other quantities at S.
        e=j0+S//2000
        for _ in range(60):
            v=ceil(e*S,self.h)
            w=root(q-v*v)
            assert w>0
            x=min(S,x0+ceil((root(S*S-x0*x0)+1)*e*S**3,N*self.c*w*self.h**2))
            f,g,t=self.bounds(x)
            rate=ceil(f*t*S**2,N*L*self.c*w)
            if j0+rate<e:
                if 2*self.lo>=S: assert v<w
                # E chosen generously but only carry the certified endpoint bound.
                return j0+rate,x,2*g*self.g*S*S//(N*H*self.C),w
            e=j0+ceil(rate*103,100)+1
        raise RuntimeError("enclosure failed")

def strips():
    cells={k:Cell(k) for k in range(N//20,root(N*N//2)+1)}
    J=[]
    for i in range(160,283):
        lo=i*(N//400)
        hi=min((i+1)*(N//400),max(cells)+1)
        j=0
        x=cells[lo].limit
        q=start(i)**2
        wmin=10*S
        for k in reversed(range(N//20,hi)):
            j,x,gain,w=cells[k].walk(j,x,q)
            wmin=min(wmin,w)
            if k<lo:
                q+=gain
        assert 1000*j<273*S,(i,j)
        J.append((j,i,wmin))
    print("shape count, worst terminal |j|, strip index, strip min |w|, S",len(J),*max(J),S)
    f_max=0
    for k,c in cells.items():
        f,g,t=c.bounds(S)
        u=c.lo
        if k>=2*N//5:
            f_max=max(f_max,f)
            assert 10*f<37*S
        else:
            assert 100*g*c.g*u**3>=13*H*S**4
            assert 100*f*t*S**3 <= L*c.c*u*(65*S*S+450*u*u)
    print("global shape bound for u>=0.4",f_max,"/",S)


def phi(m,I):
    # Upper bound for R_0 U. Here m and normalized inertia I are at scale S.
    if I*S<=m*m: return ceil(3*S*S,m)
    if I*S<=2*m*m: return ceil(2*S*S,m)+ceil(S*S,root(3*S*I-2*m*m))
    # Write Rb = sqrt(3 I/2 - 3m^2/4), 2Rb/(Rb^2-m^2/4)
    num=root(6*S*I-3*m*m)+1
    den=3*S*I-2*m*m
    return ceil(S*S,m)+ceil(2*num*S*S,den)

def check_one(a,b,U,V,f,g,W,n):
    r=f*S//V
    R=ceil(g*S,U)
    assert r>0
    if H*R<3*S*S:return 'height'
    # T chosen as radial test time. Any T past the upper optimum suffices.
    K=H-2*S
    rho=3*S**3//(H*R)
    T=root((S*S-rho*rho)*S//K)+1
    assert (K*T*T)*H*H*R*R >= S**3*(H**2*R**2-9*S**4)
    w=ceil(W*S,r)
    dl=root(max(0,2*(U-S)*S-w*w))
    du=root(2*(V-S)*S)+1
    if dl*S>K*T:return 'radial'
    assert du<2*S
    d1=ceil((root(S*S-a*a)+1)*W,r)
    rt=root(2*S*S)
    for sign in (-1,1):
        m=a*rt//S
        D=dl if sign>0 else -du
        v=(a if sign>0 else b)*D//S-d1
        v=v*(rt+int(v<0))//S
        budget=K*T-dl*S
        # Always check through 1/2 or last useful deficit step
        for i in range(1,1+(n//2 if sign>0 else min(n//2,T*n//S))):
            gap=m-ceil(7*S,2*n)
            if 5*gap<S:break
            acc=ceil(3*S**4,r*gap**2)
            v1=v-ceil(acc,n)
            m+=(v+v1)//(2*n)
            v=v1
            if m<=0:break
            I=S+(2*D*i*n-(2*S-L)*i*i)//(n*n)
            cap=ceil(phi(m,I)*S,r)
            if sign>0:
                if cap<L:return 'low-U'
            else:
                assert v<0
                budget-=max(0,H-cap)*S*(n*T-i*S)//(n*n*T)
                if budget<0:return 'loss'
    return None

def initial():
    count=Counter()
    for i in range(160,283):
        a,b=i*S//400,(i+1)*S//400
        # safe through last cell at 283/400 > sqrt(1/2)
        f=max(3*S,inv(ceil(2*b*b,S))+2*inv(3*S//2-a*a//S))
        g=37*S//10
        W=start(i)
        def resolve(U,V,f,g,depth):
            assert L<=U<V<=H and 3*S<=f<=g<=37*S//10
            reason=check_one(a,b,U,V,f,g,W,224 if depth==0 else 384)
            if reason:
                count[(depth,reason)]+=1
                return
            assert depth<9,(i,U,V,f,g)
            if (g-f)>9*(V-U):
                z=(f+g)//2
                resolve(U,V,f,z,depth+1)
                resolve(U,V,z,g,depth+1)
            else:
                z=(U+V)//2
                resolve(U,z,f,g,depth+1)
                resolve(z,V,f,g,depth+1)
        for U in range(L,H,S//125):
            resolve(U,min(H,U+S//125),f,g,0)
    print("dual count",sum(count.values()),"details",sorted(count.items()))


def constants():
    from fractions import Fraction as Q
    # In the small interval use |j| <= J and pi < 22/7.
    u,J=Q(2,5),Q(1,4)
    coefficient=Q(13,100)-J**2
    numerator=Q(22,7)*u**3*(Q(65,400)+Q(9,2)*u**2*Q(3,16))
    assert numerator**2 < Q(231,1000)**2*coefficient
    # Binary approach away from u = 0. Margin also covers a slightly wider cap.
    l,h=Q(132,100),Q(402,100)
    low,c,eps,v=17,3,Q(5,1000),Q(302,100)
    assert Q(3,4)*(20**2-1)>low**2
    assert (1+2/(low-Q(1,2)))/l<1
    assert v*v>3*(h-1)
    assert low-v*c-Q(1,2)>0 and 2/(low-v*c-Q(1,2))**3<eps
    assert h*(Q(64,100)+c*eps)**2-2+eps < -Q(2,c*c)
    assert 4*(H-S)<Q(7,2)**2*S
    print("small interval |j| < .231 and binary constants verified")

if __name__=="__main__":
    constants()
    strips()
    initial()
