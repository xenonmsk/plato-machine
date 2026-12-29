"""Certify a unique, nondegenerate turn from rational endpoint bounds.

The proof assumes the shooting inclusion, the global clearance bound and the
two reported interval integrations. No floating decisions are used.
"""
from arithmetic import *

def mul(a,b):
    v=[x*y for x in a for y in b]
    return min(v),max(v)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def lower(q):
    return F(floor_sqrt(q,10**42),10**42)
def upper(q):
    return lower(q)+F(1,10**42)
def scaled(a,b):
    return [a*10**30//1,-(-b*10**30//1)]

def inspect(path):
    obj=json.loads(path.read_bytes())
    raw=path.with_name(path.name.removesuffix('.turn.json')+'.receipt.json').read_bytes()
    w=json.loads(raw)['witness']
    ensure(hashlib.sha256(raw).hexdigest()==obj['witness_sha256'],'receipt')
    i=obj['index'];c=obj['omitted_body']-1;rho=dy(w['post_radius'])
    ensure(c in range(3)and 0<=i<len(w['legs']),'leg')
    low,high=map(dy,obj['times'])
    ensure(0<low<high and high<dy(w['center'][i//2][4+i%2])-rho,'time range')
    radii=[];radial=[];speeds=[]
    for j,packet in enumerate(obj['bracket']):
        u=list(map(pair,packet['endpoint']))
        def rel(k,h):return u[k+2] if h==0 else u[k] if h==1 else minus(u[k+2],u[k])
        radii.append([norm(rel(0,h),rel(1,h))for h in range(3)])
        speeds.append([norm(rel(4,h),rel(5,h))for h in range(3)])
        x,y,a,b=(rel(k,c)for k in (0,1,4,5))
        f=add(mul(x,a),mul(y,b))
        ensure(f[0]>0 if j else f[1]<0,'radial sign')
        radial.append(f)
    ensure(len(radii)==2,'bracket size')
    d=min(dy(z['distance'])for z in w['legs'])
    ensure(d>0 and d==F(obj['global_lower']),'global clearance')
    width=high-low
    # All pair accelerations have norm <= 4/d^2 by Newton's equation.
    dv=4*width/d**2
    dr=width*(max(upper(v[1])for v in speeds[0])+dv)
    far=min(lower(r[0])for j,r in enumerate(radii[0])if j!=c)-dr
    rmax=upper(radii[0][c][1])+dr
    vmin=lower(speeds[0][c][0])-dv
    ensure(far>rmax and vmin>0,'isolated binary')
    # g' = |v|^2 - 2/r + d_pair dot f_ext.
    gamma=vmin**2-2/d-2*rmax/far**2
    ensure(gamma>0,'radial root may not be unique')
    slope=2*dy(w['energy'])+1/rmax
    ensure(slope>0,'dilatation direction')
    # The tangent parabola at either endpoint underestimates r^2 throughout.
    squared=max(radii[j][c][0]-sq(radial[j])[1]/gamma for j in range(2))
    best=max(d,lower(squared) if squared>0 else d)
    cap=min(upper(t[c][1])for t in radii)
    ensure(0<d<=best<=cap,'bracket order')
    return dict(id=obj['id'],node=i//2,side=i%2,
       physical_pair_as_local_labels=[a+1 for a in range(3)if a!=c],
       global_minimum=scaled(d,cap),turn_radius=scaled(best,cap),time_span=scaled(low,high),
       radial_products=[scaled(*f)for f in radial],grid=10**30,
       relative_speed_floor=vmin//1,radial_derivative_floor=gamma//1,
       dilatation_derivative_floor=slope//1,other_pair_distance_over_close_floor=(far/rmax)//1)
if __name__=='__main__':print(json.dumps([inspect(Path(x))for x in sys.argv[1:]],sort_keys=True,indent=2))
