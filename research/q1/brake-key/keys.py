"""A conditional shape audit of the data bundle. Uses only Python stdlib.

Reads no period or stability numbers. For the 100+3 shooting witnesses the
terminal brake coordinates are expressed as the first two positions relative
to the third. Rigid frame changes do not affect the unordered side lengths.
The older 100+5 reference records directly enclose normalized side lengths.
No dynamical trajectories are integrated in this test.
"""
from pathlib import Path
import sys,json,hashlib,gzip,itertools,math
from fractions import Fraction as Q
from collections import Counter
def require(cond,reason):
    if not cond:raise ValueError(reason)
def dy(a):
    x,n=map(int,a.split(':'))
    require(-9000<n<9000 and abs(x).bit_length()<2000,'dyadic bounds')
    return Q(x)*Q(2)**n
def interval(a,f):
    l,r=map(f,a)
    require(l<=r,'interval order')
    return l,r
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def square(x):
    lo=min(a*a for a in x) if x[0]*x[1]>0 else Q(0)
    return lo,max(a*a for a in x)
def r2(x,y):return tuple(u+v for u,v in zip(square(x),square(y)))
def ratio(x,y):return (x[0]/y[1],x[1]/y[0])
def raw(leg):
    x,y,u,v=[interval(i,dy) for i in leg['brake']]
    a,b,c=sorted([r2(x,y),r2(u,v),r2(sub(x,u),sub(y,v))])
    require(0<a[0] and a[1]<b[0] and b[1]<c[0],'strict scalene bounds')
    return ratio(a,c),ratio(b,c)
def ref(brake,den):
    a,b=[interval(i,lambda z:Q(int(z),den)) for i in brake['sides_num']]
    require(0<a[0] and a[1]<b[0] and b[1]<1,'sorted lengths')
    return square(a),square(b)
def numbers(path):
    audit=[];rows={}
    def read(f):
        b=f.read_bytes()
        audit.append((f.relative_to(path).as_posix(),hashlib.sha256(b).hexdigest()))
        return json.loads(gzip.decompress(b) if f.suffix=='.gz' else b)
    def add(k,values):
        require(k not in rows and len(values)==2,k)
        rows[k]=values
    for label,count in [('a01',100),('five',5)]:
        obj=read(path/'data'/(label+'.json'))
        require(len(obj['orbits'])==count,label)
        den=int(obj['denominator']);require(den>0,label)
        for rec in obj['orbits']:
            add(label+'/'+rec['id'],[ref(b,den) for b in rec['phases']])
    for directory,pattern,count,label in [('atlas/proofs','*.json.gz',100,'atlas'),
                                          ('encounters/records','*.receipt.json',3,'close')]:
        fs=sorted((path/directory).glob(pattern));require(len(fs)==count,label)
        for f in fs:
            o=read(f);w=o['witness'];k=f.name.split('.')[0];legs=w['legs']
            require(w['status']=='local_inclusion' and len(legs)>=2,'inclusion')
            if label=='atlas':require(k==o['id'],'identity')
            add(label+'/'+k,[raw(legs[0]),raw(legs[-1])])
    return rows,hashlib.sha256(json.dumps(audit,separators=(',',':')).encode('ascii')).hexdigest()
S=10**90
def scale(v):
    a,b=v
    return math.floor(a*S),math.ceil(b*S)
def gap(x,y):return max(0,x[0]-y[1],y[0]-x[1])
def compare(rows):
    labels=sorted(rows)
    grid={k:[[scale(u) for u in t] for t in rows[k]] for k in labels}
    total=Counter();m={};failed=[]
    for k,l in itertools.combinations(labels,2):
        hits=[[gap(x,y) for x,y in zip(j,r)] for j in grid[k] for r in grid[l]]
        for i,label in enumerate(['short','middle','both']):
            h=[u[i] if i<2 else max(u) for u in hits]
            a=min(h)
            b=min(max(h[0],h[3]),max(h[1],h[2]))
            for test,delta in [('all',a),('unordered',b)]:
                at=label+'_'+test
                total[at]+=int(delta>0)
                if at not in m or delta<m[at][0]:m[at]=delta,k,l
            if i==2 and not b:failed.append([k,l])
    return {'scale':str(S),'motion_pairs':len(labels)*(len(labels)-1)//2,
            'separated':dict(total),'minimum_integer_gap':m,'undecided':failed}
if __name__=='__main__':
    rows,d=numbers(Path(sys.argv[1]))
    out=compare(rows);out['witness_set']=d;out['motions']=len(rows)
    print(json.dumps(out,indent=2))
