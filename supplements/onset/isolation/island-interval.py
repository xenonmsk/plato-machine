from fractions import Fraction as Q
from pathlib import Path
if not __debug__: raise RuntimeError('Assertions required')
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):
    p=[a*b for a in x for b in y]
    return min(p),max(p)
def point(x):return x,x
def absup(z):return max(map(abs,z))
def load(path):
    M={}
    for s in path.read_text().splitlines():
        if not s.startswith('entry '): continue
        _,i,j,*v=s.split();a,e,r,h=[int(z,16) for z in v]
        assert r>=0 and (int(i),int(j)) not in M
        y=a*Q(2)**e;w=r*Q(2)**h
        M[int(i),int(j)]=(y-w,y+w)
    assert len(M)==16
    return M
def test(M):
    s=Q('5.38');q=Q('22.7');J=range(4)
    B=max(sum(absup(M[i,k]) for k in J) for i in J)
    error=[]
    for i in J:
        v=Q(0)
        for j in J:
            p=mul(point(-s),M[i,j])
            for k in J:p=add(p,mul(M[i,k],M[k,j]))
            # Independent matrices on the two legs. Do not cancel widths.
            sign=1 if (i<2)==(j<2) else -1
            r=add(add(p,mul(point(sign),p)),point(q*int(i==j)))
            v+=absup(r)
        error.append(v)
    e=max(error)
    a=Q(2)**-50; b=Q(2)**-76
    threshold=Q('0.5001902023204765')
    assert Q('0.500190202320476069')<threshold<Q('0.500190202320476068')+a
    assert a/Q('1.21')+b<a
    assert B<24 and B*a+b<Q(2)**-43
    assert e<Q('.095') and (2+2*s+e)*7<4*q
    return B,e
if __name__=='__main__':
    M=load(Path("trace"))
    B,e=test(M)
    print("Norm",float(B),"error",float(e),"ratio < 4/7")
    M[0,2]=add(M[0,2],(-1,1))
    try:test(M)
    except AssertionError:print("Inflated off-diagonal rejected")
    else:raise RuntimeError('failure control')
