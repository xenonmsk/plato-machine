"""Independent integer cross-check of the two-stop table.

No trajectory integration. No import of keys.py or emit.py.
The old rows are reconstructed from x,y instead of side intervals.
Rows in the newer groups use signed integer boxes on a common dyadic grid.
"""
import gzip,hashlib,json,sys
from pathlib import Path
from itertools import combinations

D=10**12
BITS=18
def test(ok,why):
    if not ok:
        raise ValueError(why)
def checked(q):
    test(q[0]<=q[1],'reversed input')
    return q
def sub(x,y):
    return (x[0]-y[1],x[1]-y[0])
def sumsq(x,y):
    def sq(p):
        a,b=p
        return (max(a,-b,0)**2,max(b,-a)**2)
    a,b=sq(x);c,d=sq(y)
    return (a+c,b+d)
def scale(p,q):
    a,b=p;c,d=q
    test(0<a<=b<c<=d,'scalene bounds')
    return (a*D//d,-((-b*D)//c))
def xy(row,den):
    def coord(k):
        return checked(tuple(int(row[k][z+'_num']) for z in ('lo','hi')))
    x,y=coord('x'),coord('y')
    test(x[0]>0 and 2*x[1]<den and y[0]>0,'chart range')
    nx=(2*x[0]+den,2*x[1]+den); ny=(2*y[0],2*y[1])
    return scale(sumsq(nx,ny),(4*den*den,)*2)
def pairwise(row):
    nums=[[tuple(map(int,k.split(':'))) for k in box] for box in row['brake']]
    test(all(abs(e)<9000 and abs(m).bit_length()<2000 for box in nums for m,e in box),'bad dyadic')
    gap=min(e for box in nums for _,e in box)
    a,b,c,d=(checked(tuple(m<<(e-gap) for m,e in box)) for box in nums)
    s=sorted((sumsq(a,b),sumsq(c,d),sumsq(sub(a,c),sub(b,d))))
    test(0<s[0][0] and s[0][1]<s[1][0],'shortest unresolved')
    return scale(s[1],s[2])

def intervals(root):
    out={};seen=[]
    def read(f):
        b=f.read_bytes()
        seen.append((f.relative_to(root).as_posix(),hashlib.sha256(b).hexdigest()))
        return json.loads(gzip.decompress(b) if f.name.endswith('.gz') else b)
    def add(name,val):
        test(name not in out and len(val)==2,'duplicate or missing row')
        out[name]=val
    for label in ['a01','five']:
        t=read(root/'data'/(label+'.json'))
        for rec in t['orbits']:
            add(label+'/'+rec['id'],[xy(row,int(t['denominator']))for row in rec['phases']])
    for f in sorted((root/'atlas'/'proofs').glob('*.json.gz'))+sorted((root/'encounters'/'records').glob('*.receipt.json')):
        t=read(f)
        l=t['witness']['legs']
        label='atlas' if 'proofs' in f.parts else 'close'
        add(label+'/'+f.name.split('.')[0],[pairwise(l[i]) for i in (0,-1)])
    require=hashlib.sha256(json.dumps(seen,separators=(',',':')).encode()).hexdigest()
    test(require=='2a40da4a8217dd73c5b191da7d3894e587bacc16c3253ebf3a4b00ccedce21aa','wrong evidence set')
    return out
def evaluate(data):
    test(len(data)==208,'bad row count')
    owners={};rows=[]
    for name,l in sorted(data.items()):
        codes=[]
        for a,b in l:
            test(0<=a<=b<D,'bad interval')
            y=(a<<BITS)//D
            test(y==(b<<BITS)//D,'unresolved cell')
            test(owners.setdefault(y,name)==name,'false match')
            codes.append(y)
        rows.append([name,codes])
    minimum=min((max(a-d,c-b),i,k,t,u)
                for i,k in combinations(sorted(data),2)
                for t,(a,b) in enumerate(data[i]) for u,(c,d) in enumerate(data[k]))
    test(minimum[0]>=4696027,'too little separation')
    return rows,minimum
def main():
    items=intervals(Path(sys.argv[1]))
    rows,minimum=evaluate(items)
    table=json.loads(Path(__file__).with_name('table.json').read_bytes())
    test(rows==table['rows'],'different labels')
    print('Endpoint code matches',2*len(rows))
    print('Gap in units of 10^-12 and limiting pair',minimum)
    print('Checked comparisons',2*len(rows)*(len(rows)-1))
    a,b=sorted(items)[:2]
    for key,value in [('alias',items[b]),('interval',[(1,D-1),items[a][1]]),('order',[(2,1),items[a][1]])]:
        try:evaluate({**items,a:value})
        except ValueError as e:print('Rejected',key,e)
        else:raise AssertionError('negative control passed')
if __name__=='__main__':main()
