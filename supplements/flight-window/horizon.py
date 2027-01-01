"""Use the published localization and event enclosures. No orbit sampling."""
from pathlib import Path
from fractions import Fraction as F
import json,sys,hashlib
if not __debug__:
    raise RuntimeError
src=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(src).hexdigest()=="2b970c8f7d107eb3ccfcdd157566258501732ef102ecfdf0651ea7ca9a719042"
rec=json.loads(src)[1]
scale=rec['scale']
def box(key):
    return [F(x,scale) for x in key]
times=[box(e['time_minus_one']) for e in rec['events']]+[box(rec['least_relative_period'])]
letters=rec['word']
assert ''.join(str(e['middle']) for e in rec['events'])==letters=='21231232321321'
assert all(x[1]<y[0] for x,y in zip(times,times[1:]))
a=F('4.53923776354632')
r=F(1,2**33)
lo,hi=times[-1]
peaks=[(a-r,a+r),(lo/2-a-r,hi/2-a+r),(lo/2+a-r,hi/2+a+r),(lo-a-r,hi-a+r)]
active=[]
for t,u in peaks:
    k,=[i for i in range(14) if times[i][1]<t<=u<times[i+1][0]]
    active.append(k)
marks=[i for i in range(14) if letters[i-1]==letters[(i+1)%14]]
print('active flights',active,'defect centres',marks)
assert active==[2,4,9,11]
assert marks==[0,1,6,7,8,13]
for h in range(1,4):
    missed=[i for i in marks if not set(active).intersection((i+j)%14 for j in range(-h,h))]
    print('radius',h,'missed',missed)
    assert bool(missed)==(h<3)
