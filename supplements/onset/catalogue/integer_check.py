from fractions import Fraction as Q
import json
from pathlib import Path
import math
from flint import arb,arb_mat,ctx
ctx.prec=220;ctx.threads=1
if not __debug__:raise SystemExit("enable assertions")
targets=json.loads(Path("targets.json").read_text())
assert len(targets)==len(set(t['id'] for t in targets))==22
def power(k): return Q(2)**k
U=1<<320;V=1<<160
class I:
 def __init__(self,l=0,h=None):
    if isinstance(l,I):self.l,self.h=l.l,l.h
    elif h==None:self.l,self.h=math.floor(l*U),math.ceil(l*U)
    else:self.l,self.h=l,h
    assert self.l<=self.h
 def __neg__(self):return I(-self.h,-self.l)
 def __sub__(self,y):return self+(-y)
 def __rsub__(self,y):return y+(-self)
 def __add__(self,y):
    y=I(y);return I(self.l+y.l,self.h+y.h)
 __radd__=__add__
 def __mul__(self,y):
    y=I(y);w=[a*b for a in (self.l,self.h) for b in (y.l,y.h)]
    return I(min(w)//U,-((-max(w))//U))
 __rmul__=__mul__
 def norm(self):return max(-self.l,self.h)
 def around(self,r):return self+I((-r*U)//1,(-(-r*U//1)))
 def recipabs(self):
    assert self.l*self.h>0
    return I(U*U//self.norm(),-((-U*U)//min(abs(self.l),abs(self.h))))
def coord(s):
 a,b,u,v,c=s
 return [2*a+b,0,a+2*b,0,2*u+v,3*b*c,2*v+u,-3*a*c]
def phi(y,r):
 p,q,u,v,s,t,c,d=y
 if r:return [p+u,q+v,(p-u)*(s-c)+(q-v)*(t-d)]
 return [p*v-q*u]+[p*y[j]+q*y[j+1] for j in range(0,8,2)]
def diff(y,dy,r):
 p,q,u,v,s,t,c,d=y;P,Q1,B,C,S,T,E,F=dy
 if r:return [P+B,Q1+C,(P-B)*(s-c)+(Q1-C)*(t-d)+(p-u)*(S-E)+(q-v)*(T-F)]
 return [P*v-Q1*u+p*C-q*B]+[P*y[j]+Q1*y[j+1]+p*dy[j]+q*dy[j+1] for j in range(0,8,2)]
def check(A,r):
 m=len(r)
 mid=arb_mat([[arb((z.l+z.h,-321)) for z in rw] for rw in A])
 def integer(x):
    a,e=x.mid().man_exp();return int(int(a)*power(int(e))*V)
 C=[[integer(v) for v in rw] for rw in mid.inv().tolist()]
 def sparse(rw): return [(i,z.l,z.h) for i,z in enumerate(rw) if z.l or z.h]
 cols=[sparse(rw) for rw in zip(*A)];rhs=sparse(r)
 def bound(c,line,target):
    lo=hi=-target
    for i,a,b in line:
        x=c[i];lo+=x*(a if x>=0 else b);hi+=x*(b if x>=0 else a)
    return max(hi,-lo)
 Y=max(bound(c,rhs,0) for c in C)
 D=max(sum(bound(c,line,U*V*(i==j)) for j,line in enumerate(cols)) for i,c in enumerate(C))
 assert 20*(Y+D)<U*V
 return Q(Y,U*V),Q(D,U*V)
dyad_count=0; marg=[]; count=0; tests=[];widths=[]; sizes=[]; energy=[]
for i,(t,l,tx) in enumerate(zip(targets,Path('half.in').read_text().splitlines(),Path('all15.txt').read_text().splitlines(),strict=True)):
 name=t["id"]
 assert t["shape_periods"]=="1" and t["turns_per_shape"]=="0"
 name2,nx,h,j,p,g,lo,hi,pas=tx.split()
 assert (name2,h,j,p,pas)==(name,'64','16','15','pass') and int(nx)==math.ceil(Q(t['exit'])*64)+1
 f=2**156; assert 0<int(lo)<=int(hi)
 dev=Q(max(int(lo)-f,f-int(hi)),f);assert dev>Q(101,200) and g==str(int(dev*10**10))
 marg.append((dev,name)); count+=int(nx)
 x=l.split(); assert int(x[0])==i
 a,b,u,v,c,t0=map(Q,x[1:7]); N,d,p,tt,pr=map(int,x[7:12]);mode=x[12];rev=mode=='R'
 assert N>=2 and d==53 and p==58 and tt==50 and mode in 'FRT' and Q(t['period'])==t0
 if rev:assert a==-b and u==v
 seed=[a,b,u,v,c]; x0=coord(seed)
 eps=2**(320-p)
 big=[I(a)]+[I(x)+I(-eps,eps) for x in [b,u,v,c]]
 aa,bb,uu,vv,cc=big
 initial=[aa,bb,uu,(aa+2*bb)*cc,vv,-(2*aa+bb)*cc]
 widths.append(max((x-Q(y)).norm() for x,y in zip(initial,t['initial'],strict=True)))
 assert widths[-1]<Q('1e-15')*U
 z,h1=initial[3],initial[5]
 H=sum(x.recipabs() for x in [aa-bb,2*aa+bb,aa+2*bb])-uu*uu-vv*vv-z*z-h1*h1-uu*vv-z*h1
 assert (H-1).norm()<Q('1e-15')*U
 assert (t0-power(1-tt))**2*Q(H.l,U)**3>(t0-Q('1e-12'))**2
 assert (t0+power(1-tt))**2*Q(H.h,U)**3<(t0+Q('1e-12'))**2
 energy.append((H-1).norm())
 baseD=[[1,0,2,0,0,3*cc,0,0],[0,0,0,0,2,0,1,0],[0,0,0,0,1,0,2,0],[0,0,0,0,0,3*bb,0,-3*aa]]
 if rev:baseD=[[0,0,0,0,3,0,3,0],baseD[3]]
 xbig=coord(big)
 lines=iter(Path('halves-data',str(i)).read_text().splitlines())
 def read(label,test=False):
    global dyad_count
    nm,*z=next(lines).split();assert nm==label and len(z)==32
    out=[]
    for j in range(0,32,4):
        a,b,c,d=[int(v,16) for v in z[j:j+4]]
        assert c>=0
        center=a*power(b); radius=c*power(d)
        if test:assert abs(center-x0[j//4])<=radius
        out.append(I(math.floor((center-radius)*U),math.ceil((center+radius)*U)));dyad_count+=1
    return out
 w=len(baseD);m=w+8*(N-1)+1;A=[[I()]*m for j in range(m)];rhs=[]
 def put(row,where,vec,factor):
    for k,z in enumerate(vec):A[row+k][where]+=I(z)*factor
 for j in range(N):
    if j==N-1: end=read('end'); field=read('field')
    lab,ii,steps=next(lines).split();assert lab=='segment' and int(ii)==j and int(steps)>0
    sizes.append(int(steps))
    start=read('start',not j);pt=read('point');J=[read('col') for _ in range(8)]
    if not j:
        for k,dd in enumerate(baseD):
            put(0,k,[sum(x*y for x,y in zip(row,dd)) for row in zip(*J)], power(-p))
    else:
        assert all(x.l==x.h for x in start)
        rhs.extend(x-y for x,y in zip(prev,start))
        off=w+8*(j-1)
        for k in range(8): A[(j-1)*8+k][off+k]=I(-power(-d))
        if j!=N-1:
            for k,dd in enumerate(J):put(8*j,off+k,dd,power(-d))
        else:
            tail=phi(pt,rev)
            for k,dd in enumerate(J+[field]):put(8*j,off+k,diff(end,dd,rev),power(-d if k<8 else -tt))
            if not rev:
                swap=lambda x:x[2:4]+x[:2]+x[6:]+x[4:6] if mode=='T' else x
                for k,dd in enumerate(baseD):put(8*j,k,diff(swap(xbig),swap(dd),rev),-power(-p))
                tail=[x-y for x,y in zip(tail,phi(swap(x0),rev))]
            rhs.extend(tail)
    prev=pt
 tag,word=next(lines).split()
 assert tag=='word' and next(lines,None) is None
 trans={'1':'2','2':'1','3':'3'}
 if mode=='R': text=word+'3'+''.join(trans[i] for i in reversed(word[1:]))
 elif mode=='T': text=word+''.join(trans[i] for i in word)
 else:text=word*2
 assert text==t['seq'] and len(text)%2==0 and set(text)==set('123')
 assert not any(text[k]==text[k-1] for k in range(len(text)))
 assert t['iji']==[k for k in range(len(text)) if text[k]==(text*2)[k+2]] and t['iji'] and not t['ii']
 assert all((text*2)[k:k+len(text)]!=text for k in range(2,len(text),2))
 norm,err=check(A,rhs);tests.append((norm+err,i))
 print(i,mode,name,'max',math.ceil(norm*10**12),math.ceil(err*10**12),math.ceil((norm+err)*10**12),'e-12',flush=True)
print('worst',max(tests)[1],math.ceil(max(tests)[0]*10**12),'e-12; max distance',math.ceil(Q(max(widths)*10**21,U)),'e-21; max H-1',math.ceil(Q(max(energy)*10**21,U)),'e-21')
print('arcs',count,'tightest',min(marg),'dyads',dyad_count,'segments',len(sizes),'steps',sum(sizes))
