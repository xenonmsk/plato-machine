"""Adverse controls and rational checks for the referee notes."""
from fractions import Fraction as R
from itertools import permutations
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from geometry import (ROOT,S,B,ONE,ball,node,split,sub,add,rat,norm,separation,
                      dot,det,field,crossing,event_info,Reject)
from clock import radius_jet,bisect_integral
from finite import endpoint,record,primitive


def overlap(x,y):
    return x.l<=y.r and y.l<=x.r


def physics():
    count=0
    for path in sorted(ROOT.glob('arc???.dat')):
        values=list(map(float,path.read_text().split()[12:]))
        for i in range(123):
            row=values[18*i:18*(i+1)]
            q=node(row)
            z,w,u,v=split(q)
            left,right=sub(u,rat(separation(z),1,2)),add(u,rat(separation(z),1,2))
            K=norm(w)*norm(z).recip()+norm(v).rat(1,3)
            U=norm(z).recip()+norm(left).root().recip()+norm(right).root().recip()
            assert (ONE+K-U).sign()==0
            assert (det(z,w)+det(u,v).rat(2,3)).sign()==0
            # With exact point data, compare the explicit first/second fields
            # and the order-one/two terms of the separate time recurrence.
            center=[ball(x) for x in row[2:10]]
            jets,b=radius_jet(center,ONE,3,True)
            assert all(overlap(x,y) for x,y in zip(field(center),jets[0]))
            assert all(overlap(x,y.rat(2)) for x,y in zip(field(center,True),jets[1]))
            count+=1
    assert count==984
    print('984 node boxes compatible with E=-1 and angular momentum zero.')
    print('First and second derivatives overlap in',16*count,'component tests at all node centres.')


def must_reject(label,call,expected):
    try:
        call()
    except expected:
        print('Rejected',label)
    else:
        raise RuntimeError('missed '+label)


def controls():
    q=[ball(i) for i in (1,0,0,0,2,0,0,0)]
    must_reject('tangent area zero',lambda:crossing(q,0,True),Reject)
    q=[ball(i) for i in (0,0,1,0,2,0,0,0)]
    must_reject('collision at the regular origin',lambda:event_info(q),Reject)
    q=[ball(i) for i in (1,0,1,0,0,0,0,1)]
    q[4]=ball(.5)
    must_reject('tied longest pair at a binary end',lambda:crossing(q,0,True),Reject)
    for s in range(2):
        v=list(map(float,(ROOT/f'arc{s}10.dat').read_text().split()[4:]))
        a=v[8:]
        row1,row2=a[18*121:18*122],a[18*122:18*123]
        must_reject(f'inverted canonical order for bit {s}',
                    lambda:endpoint(row2,v[2:4],v[6:8],a[-7:-5],a[-2:],1-s,True),
                    AssertionError)
        assert row1[0]==row2[0]
        h=ball(row1[1])
        delta=ball(a[-8],a[-3])
        q,e=node(row1),node(row2)
        corrected=bisect_integral(q,e,h+delta,4,8)
        uncorrected=bisect_integral(q,e,h,4,8)
        gap=(uncorrected-corrected).rat(1-2*s)
        assert gap.l*10**6>4*S
        print(f'Omitting the final correction on arc{s}10 separates the two conditional last-segment')
        print('  time intervals by more than',(gap.l*10**12-1)//S,'/10^12.')
    assert not primitive(record('0101')) and primitive(record('01'))
    print('Imprimitive alternating itinerary identified.')


def covectors():
    # Deliberately distinct masses, moving base length and base frame.
    # This is an exact algebra check. Persistence is an analytic argument.
    def mult(a,x):
        return a*x[0],a*x[1]
    def total(v):
        v=tuple(v)
        return tuple(map(sum,zip(*v)))
    def turn(q):
        return -q[1],q[0]
    def rigid(q,sign):
        return (3*q[0]-4*q[1])/5,sign*(4*q[0]+3*q[1])/5
    count=0
    for masses in permutations((R(101,100),R(1),R(99,100))):
        for x,y in ((R('.19814'),R('.1387')),(R('.00005'),R('.8651'))):
            for sign in (1,-1):
                p=(R(1,10**5),R(-2,10**5))
                unit=((-R(1,2),0),(R(1,2),0),(x,y))
                center=mult(1/sum(masses),total(mult(m,q) for m,q in zip(masses,unit)))
                L=R(37,11)
                Q=[rigid(mult(L,sub(q,center)),sign) for q in unit]
                u=dot(sub(unit[2],unit[1]),p),det(sub(unit[2],unit[1]),p)
                mom=(u,mult(-1,add(u,p)),p)
                velocities=[rigid(mult(1/(m*L),r),sign) for m,r in zip(masses,mom)]
                M=[mult(m,v) for m,v in zip(masses,velocities)]
                assert total(M)==(0,0)
                assert total(mult(m,q) for m,q in zip(masses,Q))==(0,0)
                assert sum(dot(a,b) for a,b in zip(Q,M))==0
                assert sum(det(a,b) for a,b in zip(Q,M))==0
                for dx in ((R(1),R(0)),(R(0),R(1))):
                    dc=mult(masses[2]/sum(masses),dx)
                    variation=[]
                    for i,q in enumerate(Q):
                        free=sub(dx if i==2 else (0,0),dc)
                        variation.append(total((rigid(mult(L,free),sign),
                                                mult(R(2,7),q),mult(R(-5,9),turn(q)),
                                                (R(13,17),R(-8,19)))))
                    assert sum(dot(m,z) for m,z in zip(M,variation))==dot(p,dx)
                    count+=1
    assert count==48
    print('48 exact unequal-mass endpoint pairings passed, including reflections and frame variations.')


def quantitative():
    assert 110*R('.035')*18<14*5
    assert 110*R('.037')*5<R('1.133')*18
    x,y=R('.005'),R('.025')
    p,q=R('.007'),R('.030')
    lower=R('.43')*R(29,30)*(38*x*x+12*x*y+58*y*y)/(58*38-6*6)
    upper=R(37,36)*(36*p*p+16*p*q+56*q*q)/(56*36-8*8)
    assert lower==R(160863,21680000000)>R(1,135000)
    assert upper==R(171199,5856000000)<R('3.05e-5')
    rho=R(1,77000)
    assert upper*(rho+1/rho)<R('2.26')
    assert R(2,5)*R('140e-12')**2*135000**4==R('2.6040609')>2
    assert 4*R('6e-9')**2*R('2.30')/4==R('8.28e-17')
    print('Extra cone inequalities by rational arithmetic:',lower,upper)
    print('Common ratio 1/77000 and lower rate 1/135000 passed.')


if __name__=='__main__':
    physics()
    controls()
    covectors()
    quantitative()
    print('Adverse and consistency tests passed.')
