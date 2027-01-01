"""Fixed point tests on half-arc records. Run with python-flint 0.9.0."""
from flint import arb as B,arb_mat as Mat,ctx
from pathlib import Path
import json,sys
from fractions import Fraction as Q
ctx.prec=220
if not __debug__:raise SystemExit('enable assertions')
items=json.load(open('targets.json'))
def dyads(line):
 z=line.split()[1:];assert len(z)==32
 out=[]
 for j in range(0,32,4):
    a,e,r,s=map(lambda x:int(x,16),z[j:j+4])
    assert r>=0
    b=B((a,e),(r,s))
    def q(t):
        m,k=t.man_exp()
        return int(m)*Q(2)**int(k)
    assert abs(q(b.mid())-a*Q(2)**e)+r*Q(2)**s<=q(b.rad())
    assert (r==0)==b.is_exact()
    out.append(b)
 return out
def read(i):
 row=Path('half.in').read_text().splitlines()[i].split()
 assert int(row[0])==i
 a,b,u,v,c,t=map(B,row[1:7]);n,d,p,q=map(int,row[7:11])
 mode=row[12];assert mode in ('R','T','F')
 rev=mode=='R'; width=2 if rev else 4; delta=B(2)**-p
 if rev:
    assert Q(row[1])+Q(row[2])==0 and Q(row[3])==Q(row[4])
 def fat(x):return x+B(0,delta)
 C,D,F,G=map(fat,(c,b,u,v))
 initial=[a,D,F,(a+2*D)*C,G,-(2*a+D)*C]
 assert all(abs(x-B(z))<B('1e-15') for x,z in zip(initial,items[i]['initial'],strict=True))
 assert Q(row[6])==Q(items[i]['period']) and d==53 and p==58 and q==50
 assert Q(row[1])==Q(items[i]['initial'][0]) and a!=0
 x,y,U,V,X,Y=initial
 H=1/abs(x-y)+1/abs(2*x+y)+1/abs(x+2*y)-(U*U+V*V+X*X+Y*Y+U*X+V*Y)
 assert abs(H-1)<B('1e-15')
 T=(t+B(0,B(2)**(1-q)))*H*H.sqrt()
 assert abs(T-t)<B('1e-12')

 def origin(a,b,c,u,v):return [2*a+b,0,a+2*b,0,2*u+v,3*b*c,2*v+u,-3*a*c]
 E=origin(a,b,c,u,v); V=origin(a,D,C,F,G)
 lift=Mat([[1,0,0,0],[0]*4,[2,0,0,0],[0]*4,[0,2,1,0],[3*C,0,0,3*D],[0,1,2,0],[0,0,0,-3*a]])
 if rev:lift=lift*Mat([[0,0],[1,0],[1,0],[0,1]])
 def phi(x):
    if rev:return [x[0]+x[2],x[1]+x[3],sum((x[k]-x[k+2])*(x[k+4]-x[k+6]) for k in (0,1))]
    return [x[0]*x[3]-x[1]*x[2]]+[x[0]*x[k]+x[1]*x[k+1] for k in (0,2,4,6)]
 def linear(x):
    if rev:
        w=[x[4]-x[6],x[5]-x[7],x[6]-x[4],x[7]-x[5],x[0]-x[2],x[1]-x[3],x[2]-x[0],x[3]-x[1]]
        return Mat([[1,0,1,0,0,0,0,0],[0,1,0,1,0,0,0,0],w])
    return Mat([[x[3],-x[2],-x[1],x[0],0,0,0,0]]+[
      [int(j<2)*x[k+(j%2)]+int(k<=j<k+2)*x[j%2] for j in range(8)] for k in (0,2,4,6)])
 lines=iter(Path('halves-data',str(i)).read_text().splitlines())
 def take(label):
    l=next(lines);assert l.split()[0]==label
    return dyads(l)
 m=width+8*(n-1)+1
 A=Mat(m,m);f=Mat(m,1)
 widths=[delta]*width+[B(2)**-d]*(m-width-1)+[B(2)**-q]
 def tile(r,c,W):
    for j in range(W.nrows()):
        for l in range(W.ncols()):
            A[r+j,c+l]+=W[j,l]*widths[c+l]
 for k in range(n):
    if k==n-1:
        end=take('end');field=take('field')
    _,j,num=next(lines).split();assert int(j)==k and int(num)>0
    start=take('start');pt=take('point')
    J=Mat([take('col') for _ in range(8)]).transpose()
    if k:
        assert all(x.is_exact() for x in start)
        for j in range(8):
            f[8*(k-1)+j,0]=prev[j]-start[j]
            A[8*(k-1)+j,width+8*(k-1)+j]=-widths[width+8*(k-1)+j]
    else:
        assert all(x.overlaps(B(y)) for x,y in zip(start,E))
        J=J*lift
    if k<n-1:tile(8*k,0 if not k else width+8*(k-1),J)
    else:
        last=m-width-1
        P=linear(end)
        tile(last,m-9,P*J)
        tile(last,m-1,P*Mat([field]).transpose())
        rhs=phi(pt)
        if not rev:
            perm=[2,3,0,1,6,7,4,5] if mode=='T' else range(8)
            W=Mat([[int(l==j) for j in range(8)] for l in perm])
            tile(last,0,-linear([V[l] for l in perm])*W*lift)
            rhs=[z-x for z,x in zip(rhs,phi([E[l] for l in perm]))]
        for j,z in enumerate(rhs):f[last+j,0]=z
    prev=pt
 tag,w=next(lines).split();assert tag=='word' and next(lines,None) is None
 swap=lambda s:s.translate(str.maketrans('12','21'))
 if mode=='R':raw=w+'3'+swap(w[:0:-1])
 elif mode=='F':raw=w+w
 else:raw=w+swap(w)
 assert raw==items[i]['seq'] and not any(raw[j:]+raw[:j]==raw for j in range(2,len(raw),2))
 assert sum(raw[j]==raw[j-1] for j in range(len(raw)))==0
 assert any(raw[j]==raw[j-2] for j in range(len(raw)))
 mid=Mat([[A[j,k].mid() for k in range(m)] for j in range(m)])
 C=mid.inv()
 Y=C*f; R=C*A
 bmax=max(abs(y[0]).upper() for y in Y.tolist())
 rmax=max(sum(abs(Z-B(j==k)) for k,Z in enumerate(r)).upper() for j,r in enumerate(R.tolist()))
 print(i,items[i]['id'],mode,'correction',float(bmax.upper()),'defect',float(rmax.upper()),'word',len(raw),flush=True)
 assert bmax+rmax<B(1)/20
 return T
if __name__=='__main__':
 for i in (sys.argv[1:] or range(len(items))):read(int(i))
