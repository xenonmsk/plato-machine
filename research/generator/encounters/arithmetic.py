"""Independent final checks on stored enclosures using only integer fractions.

A successful check assumes the flow, derivative and force enclosures. It does
not replace the physical integration. No FLINT package or compiled code needed.
"""
import hashlib,json,sys
from pathlib import Path
from fractions import Fraction as F
from math import isqrt

def ensure(q,what):
    if not q: raise ValueError(what)

def dy(s):
    m,e=map(int,s.split(':'))
    ensure(abs(e)<9000 and abs(m).bit_length()<2000,'dyadic')
    return F(m)*F(2)**e

def pair(p):
    lo,hi=map(dy,p)
    ensure(lo<=hi,'interval order')
    return lo,hi

def minus(x,y):return x[0]-y[1],x[1]-y[0]
def sq(x):return (0 if x[0]<=0<=x[1] else min(v*v for v in x)),max(v*v for v in x)
def norm(x,y):return tuple(a+b for a,b in zip(sq(x),sq(y),strict=True))
def floor_sqrt(q,scale):return isqrt(q*scale*scale//1)
def short_sides(leg):
    # The archived coordinates are q1-q3 and q2-q3. Rotation is irrelevant.
    x,y,u,v=map(pair,leg['brake'])
    a,b,c=sorted([norm(x,y),norm(u,v),norm(minus(x,u),minus(y,v))])
    ensure(0<a[0]<=a[1]<b[0]<=b[1]<c[0],'strict scalene sides')
    S=10**42
    return [(floor_sqrt(t[0]/c[1],S),floor_sqrt(t[1]/c[0],S)+1)for t in (a,b)]

def exactcheck(receipt,raw):
    ensure(hashlib.sha256(raw).hexdigest()==receipt['input_sha256'],'input mismatch')
    rec=json.loads(raw)
    w=receipt['witness']
    ensure(w['status']=='local_inclusion' and w['format']=='trisolaris.arb-chain.v1','type')
    m=len(w['center'])
    ensure(m==rec['m'] and 1<=m<=512 and len(w['legs'])==2*m,'flight count')
    ensure(rec['masses']==[1,1,1] and rec.get('G',1)==1,'model')
    E=dy(w['energy']); R=F(2)**(-w['radius_exponent'])
    eps,delta,rho=(dy(w[k])for k in ('defect_upper','delta_upper','post_radius'))
    ensure(E<0 and 0<=delta<1 and eps>=0 and 0<rho<R,'contraction')
    if w['norm']=='uniform':
        ensure(eps+delta*R<R and eps<=(1-delta)*rho,'uniform inclusion')
    else:
        ensure(w['norm']=='weighted' and len(w['weights'])==6*m,'weights')
        for row in w['weights']:
            h,d,t=map(dy,row)
            ensure(0<h<=rho and 0<=d<=eps and 0<=t<=delta*h and d+t<h,'weighted inclusion')
    centre=F(0)
    for row in w['center']:
        a,b,u,v,s,t=map(dy,row)
        c,d=-2*a-b,a+2*b
        ensure(min(c,d)>3*R and min(s,t)>R,'Euler order and durations')
        umax=abs(u)+R;vmax=abs(v)+R
        wmax=vmax*(c+3*R)/(d-3*R)
        Umin=1/(b-a+2*R)+1/(c+3*R)+1/(d+3*R)
        # Both coefficients c,d are positive, so w has the sign of v.
        lower=4*(E+Umin)-3*umax**2-4*(vmax**2+vmax*wmax+wmax**2)
        ensure(lower>0,'velocity branch')
        centre+=2*(s+t)
    T0,T1=centre-4*m*rho,centre+4*m*rho
    a,b=pair(w['T']); p,q=pair(w['T_star'])
    ensure(0<a<=T0<=T1<=b and 0<p<=q,'period enclosure')
    ensure(p**2<=T0**2*(-E)**3 and q**2>=T1**2*(-E)**3,'scaled period')
    distances=[dy(z['distance'])for z in w['legs']]
    ensure(min(distances)>0 and all(int(z['steps'])>0 for z in w['legs']),'collision bound')
    traces=[pair(w['stability'][key]) for key in ('trace','trace_square')]
    unstable=any(lo>8 or hi< -8 for lo,hi in traces)
    ensure(w['stability']['result']==('linearly_unstable' if unstable else 'inconclusive'),'trace claim')
    shapes=[short_sides(w['legs'][j]) for j in (0,-1)]
    gap=max(max(x-v,u-y,0)for (x,y),(u,v)in zip(*shapes,strict=True))
    return dict(id=rec['id'],legs=2*m,steps=sum(z['steps']for z in w['legs']),
         normalized_period_grid_1e42=[p*10**42//1,-(-q*10**42//1)],
         distance_lower_grid_1e42=min(distances)*10**42//1,
         sides_grid_1e42=shapes,brake_difference_lower_grid_1e42=gap,
         delta_upper=float(delta),posterior_radius=float(rho),linearly_unstable=unstable)

def read(p):
    raw=p.with_name(p.name.removesuffix('.receipt.json')+'.jsonl').read_bytes().strip()
    r=json.loads(p.read_bytes())
    answer=exactcheck(r,raw)
    for key,val in [('delta_upper','1:0'),('post_radius','1:0'),('T_star',['1:0','2:0'])]:
        w=r['witness'];old=w[key];w[key]=val
        try:exactcheck(r,raw)
        except ValueError:pass
        else:raise AssertionError('missed invalid '+key)
        finally:w[key]=old
    return answer

if __name__=='__main__':print(json.dumps([read(Path(s))for s in sys.argv[1:]],indent=2,sort_keys=True))
