"""Cross-check raw words, full periods and strict exit floor on the declared list."""
import json
from fractions import Fraction as Q
from pathlib import Path
if not __debug__: raise RuntimeError("Enable assertions")
rows=json.loads(Path('targets.json').read_text())
assert len(rows)==len(set(r['id'] for r in rows))==22
lines=Path('all15.txt').read_text().splitlines()
periods=[]
for i,(r,l) in enumerate(zip(rows,lines,strict=True)):
    w=r['seq']
    assert len(w)%2==0 and set(w)==set('123')
    assert all(w[j]!=w[j-1] for j in range(len(w)))
    assert r['reduced']==w and r['ii']==[]
    assert r['iji']==[j for j in range(len(w)) if w[j]==(w*2)[j+2]] and r['iji']
    assert all((w*2)[j:j+len(w)]!=w for j in range(2,len(w),2))
    t=Q(r['period'])
    assert all(abs(t-old)>2*Q('1e-12') for old in periods)
    periods.append(t)
    name,_,_,_,_,_,a,b,flag=l.split()
    assert name==r['id'] and flag=='pass'
    assert 0<int(a)<=int(b)
    assert max(Q(int(a),2**156)-1,1-Q(int(b),2**156))>Q('.5061748259')
print("All cyclic seams, period separations and exit bounds pass.")
