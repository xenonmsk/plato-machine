"""Independent finite checks of arithmetic inputs, boundaries and coding.

Run from anywhere as python3 -IB finite.py.  No packaged code is imported.
"""
import hashlib
from fractions import Fraction as R
from itertools import product, permutations
from math import nextafter, inf
from pathlib import Path
from struct import pack, unpack

if not __debug__:
    raise RuntimeError("enable assertions")
# Isolated Python does not add this script's own directory to the path.
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from geometry import (ROOT, P, S, ONE, B, node, ball, split, add, sub, scale, rat,
                      complex_product, separation, norm, dot, det)

CODE=('32132322323123','32132122123123')
RAW=('3232132','3231231')
PERM=((0,2,1),(1,2,0))
BIT=(0,1)


def distance(q,i,j):
    return norm(sub(q[i],q[j]))


def endpoint(data,shape,rad,mom,width,s,terminal):
    i=int(data[0])
    j,k=(i+1)%3,(i+2)%3
    z,w,u,v=split(node(data))
    q,p=[None]*3,[None]*3
    x=rat(separation(z),1,2)
    y=scale(complex_product(z,w),norm(z).recip())
    q[i],p[i]=rat(u,2,3),rat(v,2,3)
    q[j],p[j]=sub(x,rat(u,1,3)),sub(y,rat(v,1,3))
    q[k],p[k]=sub(rat(x,-1),rat(u,1,3)),sub(rat(y,-1),rat(v,1,3))
    # Determine the order directly from distances without chart-code decoding.
    orders=[]
    for a,b,c in permutations(range(3)):
        base=distance(q,a,b)
        left,right=distance(q,a,c),distance(q,b,c)
        if base.l>left.r and left.l>right.r:
            orders.append((a,b,c))
    assert orders==[PERM[s] if terminal else (0,1,2)]
    a,b,c=orders[0]
    edge=sub(q[b],q[a])
    axis=sub(q[c],rat(add(q[a],q[b]),1,2))
    sign=det(edge,axis).sign()
    assert sign==(-1 if terminal and s else +1)
    # The initial-to-terminal signed area relative to the *fixed* labels flips.
    assert det(sub(q[1],q[0]),sub(q[2],q[0])).sign()==(-1 if terminal else +1)
    db=norm(edge)
    assert db.l>8*S
    aligned=(dot(edge,axis)*db.recip(), (det(edge,axis)*db.recip()).rat(sign),
             dot(edge,p[c]), det(edge,p[c]).rat(sign))
    for y0,mid,r in zip(aligned,shape+mom,rad+width):
        t=ball(mid,r)
        assert max(t.l,y0.l)<=min(t.r,y0.r)
    # Necessary consistency conditions at the nodes, not a proof of a root.
    zero=B(0,0)
    D=sum((dot(q[t],p[t]) for t in range(3)),zero)
    L=sum((det(q[t],p[t]) for t in range(3)),zero)
    K=sum(map(norm,p),zero).rat(1,2)
    U=sum((distance(q,t,(t+1)%3).root().recip() for t in range(3)),zero)
    assert D.sign()==L.sign()==(ONE+K-U).sign()==0
    for vector in p:
        assert norm(vector).r*10**6<S
    assert all(distance(q,t,(t+1)%3).l*25>49*S for t in range(3))
    return orders[0]


def nearest(text):
    # Distinct from shift/divide conversion in the supplied driver.
    x=float(text)
    w=unpack('>Q',pack('>d',x))[0]
    if not x:
        assert R(text)==0 and (w>>63)==int(text.startswith('-'))
        return x
    y,z=R(nextafter(x,-inf)),R(nextafter(x,inf))
    a=2*R(text)-R(x)
    assert (y<a<z) or (w%2==0 and a in (y,z))
    assert (1<<P)%x.as_integer_ratio()[1]==0
    return x


def inputs():
    base=ROOT.parent
    hashes={name:sha for sha,name in map(str.split,(base/'SHA256SUMS').read_text().splitlines())}
    assert len(hashes)==14
    for name,sha in hashes.items():
        assert hashlib.sha256((base/name).read_bytes()).hexdigest()==sha
    print('Verified 14 source/witness digests against the supplied local manifest.')
    X,Y={},{}
    tokens,tubes,switches=0,0,0
    for s,a,b in product(BIT,repeat=3):
        name='arc%d%d%d.dat'%(s,a,b)
        t=(ROOT/name).read_text().split()
        assert len(t)==2236
        header=list(map(int,t[:4]))
        assert header==[123,12+8*s,21,4-3*s]
        tubes+=122*header[1]
        v=list(map(nearest,t[4:]))
        tokens+=len(v)
        rows=[v[8+i*18:8+(i+1)*18] for i in range(123)]
        assert all(r[0] in range(3) and all(x>0 for x in r[10:]) for r in rows)
        assert all(r[1]>0 for r in rows[:-1])
        assert rows[-1][1]==0 and rows[-1][0]==rows[-2][0]
        assert R(rows[-2][1])+R(v[-8])-R(v[-3])>0
        switches+=sum(r[0]!=u[0] for r,u in zip(rows,rows[1:]))
        c,w,E,W=v[:4],v[4:8],v[-10:-5],v[-5:]
        assert all(x>0 for x in w+W)
        assert all(abs(R(E[j]))+R(W[j])<R(1,10000) for j in (0,1,3,4))
        if a!=b:
            assert (-1)**(s+a)*R(E[1])-R(W[1])>R('8.74e-8')
        if a:
            assert (-1)**s*R(E[4])-R(W[4])>R('7.45e-6')
        assert 4*(R(w[2])**2+R(w[3])**2)<R('6e-9')**2
        X[s,a,b]=(c[:2],w[:2]); Y[s,a,b]=(c[2:],w[2:])
        endpoint(rows[0],c[:2],w[:2],E[:2],W[:2],s,False)
        order=endpoint(rows[-1],c[2:],w[2:],E[3:],W[3:],s,True)
        tail=''.join(str(1+order.index(int(r)-1)) for r in RAW[s])
        assert tail[::-1]+tail==CODE[s]
    assert tokens==17856 and tubes==15616
    print('Nearest-even midpoint cells checked for',tokens,'tokens. Planned Taylor tubes',tubes)
    print('Direct Cartesian side order, orientation, shape and momenta checked on 16 end boxes.')
    print('Excluded brakes at every switching Y and every X with different side flags.')
    print('Charts change',switches,'times, with none at the final junction.')
    for s,a,b in product(BIT,repeat=3):
        assert X[s,a,b]==X[s,b,a]
        assert Y[s,a,b]==Y[0 if a else s,a,0]
        lo,hi=R(X[s,a,b][0][0])-R(X[s,a,b][1][0]),R(X[s,a,b][0][0])+R(X[s,a,b][1][0])
        assert R('.198')<lo<hi<R('.199')
        assert hi<R('.19811') if s else lo>R('.19813')
    # Recover all circumstances needed by a word, including duplicate letters.
    pair,ordinary,switch=set(),set(),set()
    for i,j,k,l in product(BIT,repeat=4):
        a,b,c=i^j,j^k,k^l
        left,right,following=(j,a,b),(j,b,a),(k,b,c)
        pair.add((left,right))
        assert X[left]==X[right] and Y[right]==Y[following]
        if j==k:
            ordinary.update((right,following))
        else:
            switch.add((right,following))
    assert (len(pair),len(ordinary),len(switch))==(8,4,8)
    print('Local incidence patterns from four-letter windows:',len(pair),len(ordinary),len(switch),
          'giving 40 signed rows and 80 face tests.')
    # Assign six possible orders of *objects* at Y. No interchange of masses.
    for mass in permutations(('a','b','c')):
        for s in BIT:
            p=PERM[s]
            x=tuple(mass[p.index(i)] for i in range(3))
            assert tuple(x[j] for j in p)==mass
    print('Restored all 12 ordered Y mass lists through the corresponding X charts.')


def cycle(w,j=1):
    j%=len(w)
    return w[j:]+w[:j]


def primitive(w):
    return w not in (w+w)[1:-1]


def canonical(w):
    return min(cycle(w,j) for j in range(len(w)))


def record(w):
    return ''.join(CODE[int(a)] for a in w)


def gap_pattern(r,j):
    # Double at a seam has the equality pattern AABC; at a centre AABA.
    a,b,c,d=(r[(j+k)%len(r)] for k in range(4))
    if a!=b:
        return '-'
    if len({a,c,d})==3:
        return 'Y'
    assert a==d and c!=a
    return 'X'


def recover(r):
    starts=[i for i in range(len(r)) if gap_pattern(r,i)=='Y']
    j=starts[0]
    assert len(starts)*14==len(r)
    mark=cycle(r,j)[:4]
    t=cycle(r,j+1).translate(str.maketrans(mark[1:],'321'))
    return ''.join(str(CODE.index(t[i:i+14])) for i in range(0,len(t),14))


def reflected_count(d):
    # Subtract all shorter indexed reflected words; no Mobius implementation.
    rows={}
    for m in range(1,d+1):
        if d%m:
            continue
        nY=2**((m+1)//2)
        nX=2**(m//2+1)
        for e in rows:
            if m%e==0:
                nY-=rows[e][0]
                nX-=rows[e][1]
        rows[m]=(nY,nX)
    assert sum(rows[d])%2==0
    return sum(rows[d])//2


def raw():
    assert all(u==u[::-1] for u in CODE)
    for s,t in product('01',repeat=2):
        r=record(s+t)
        assert ''.join(gap_pattern(r,i) for i in range(14))=='------X------Y'
        for order in permutations('123'):
            named=r.translate(str.maketrans('123',''.join(order)))
            for rev in (named,named[::-1]):
                for j in range(28):
                    assert canonical(recover(cycle(rev,j)))==canonical(s+t)
    print('Raw seam recovery after all permutations, directions and shifts of every two-packet word.')
    # Check that no additional raw reflection, including at an odd site, is hidden.
    trip_count=0
    axis_stats=[]
    for d in range(1,17):
        nYX=nYY=nXX=0
        for w in map(''.join,product('01',repeat=d)):
            if not primitive(w) or w!=canonical(w):
                continue
            r=record(w)
            assert primitive(r)
            axes=[j for j in range(2*d) if cycle(w[::-1],-j)==w]
            # r_i=r_{14j-1-i} describes reflection about marker j.
            rev=r[::-1]
            if not axes:
                assert rev not in r+r
                continue
            assert len(axes)==2 and axes[1]-axes[0]==d
            assert all(cycle(rev,-14*j)==r for j in axes)
            assert recover(r)==cycle(w,1)
            if d%2:
                nYX+=1
            elif axes[0]%2:
                nXX+=1
            else:
                nYY+=1
            for j in axes:
                path=cycle(r,7*j)
                assert path[:7*d]==path[7*d:][::-1]
                trip_count+=1
        count=nYX+nYY+nXX
        assert count==reflected_count(d)
        axis_stats.append((nYX,nYY,nXX))
    assert axis_stats[0]==(2,0,0) and axis_stats[1]==(0,0,1)
    assert reflected_count(203)==2**102-32782
    print('Primitive counts through d=16:',list(map(sum,axis_stats)))
    print('Axis pairs (YX,YY,XX):',axis_stats)
    print('Reflected directed half trips tested:',trip_count,'and the d=203 integer identity passed.')


def truncated():
    count=0
    for N in range(2,10):
        for w in map(''.join,product('01',repeat=N)):
            for a,b in product(BIT,repeat=2):
                # The half trip is measured physically in units of seven events.
                r=record(w)[7*a:14*N-7*b]
                mirror=r+r[::-1]
                W=w+w[a:N-b][::-1]
                assert 2*N-a-b==len(W)
                assert cycle(record(W),7*a)==mirror
                assert primitive(W)==primitive(mirror)
                assert W.count('1')==2*w.count('1')-a*int(w[0])-b*int(w[-1])
                count+=1
    print('Part II, all four axis choices, N=2..9:',count,'half-word checks including empty reverse piece.')


def entropy():
    def poly(s,n):
        v=R(1)
        for i in range(n,0,-1):
            v=1-s*v/i
        return v
    lo,hi=R('.03680163835'),R('.03680163883')
    lower=sum(poly(2*lo*R(s),19) for s in ('9.41733216','9.41735052'))-1
    upper=1-sum(poly(2*hi*R(s),20) for s in ('9.41733204','9.41735040'))
    assert lower>R('1e-10') and upper>R('7e-11')
    print('Rational entropy residuals exceed',int(lower*10**15),int(upper*10**15),'units of 10^-15.')
    assert R('9.41733204')*2>R('18.8344')
    assert R('9.41735052')*2<R('18.835')
    assert R('9.41735052')-R('9.41733204')<R('.0003')


if __name__=='__main__':
    inputs()
    raw()
    truncated()
    entropy()
    print('All finite checks passed.')
