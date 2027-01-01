"""Exact integer arithmetic. Inputs from the generator. No actual orbits inferred."""
from itertools import combinations,permutations,product
from math import ceil
from fractions import Fraction
from pathlib import Path
import hashlib,json
if not __debug__: raise RuntimeError("Assertions required")
raw=Path(__file__).with_name("weights.json").read_bytes()
d=json.loads(raw)
s=d["scale"]
W={name:r['integral'] for name,r in d['records'].items() if name!='s01'}
assert len(W)==8 and s==10**32
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def det(a,b,c):
 return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0])
def extreme(w,order):
 x=[l for l,h in w]
 left=5*s//2-sum(x)
 assert left>=0 and all(l<=h for l,h in w)
 for i in order:
  delta=min(left,w[i][1]-x[i])
  x[i]+=delta
  left-=delta
 assert left==0
 return tuple(x)
def neg(x):return tuple(-v for v in x)
def sub(i,j):return tuple(int(k==i)-int(k==j) for k in range(3))
def point(rows):
 a,b,c,z=zip(*rows)
 D=det(a,b,c)
 if not D:return None
 x=det(z,b,c),det(a,z,c),det(a,b,z)
 if D<0:return neg(x),-D
 return x,D
def compatible(x,D,rows):
 return all(dot(r,x)<=b*D for *r,b in rows)
def run():
 signs=[]
 for keys in combinations(W,3):
  corners=[det(*a) for a in product(*(list(product(*W[k])) for k in keys))]
  assert len(corners)==512 and min(corners)*max(corners)>0
  signs.append(min(map(abs,corners)))
 out={i:(Fraction(0),None) for i in range(3,9)}
 checked=0
 for order in permutations(range(3)):
  cut=[(*sub(i,j),0) for i,j in zip(order,order[1:])]
  pairs={k:[(*extreme(v,order),s),(*neg(extreme(v,order[::-1])),s)] for k,v in W.items()}
  for active in combinations(cut+sum(pairs.values(),[]),3):
   checked+=1
   hit=point(active)
   if not hit:continue
   x,D=hit
   if not compatible(x,D,cut):continue
   keys=[k for k,v in pairs.items() if compatible(x,D,v)]
   val=Fraction(max(map(abs,x)),D)
   for i in range(3,len(keys)+1):
    if val>out[i][0]:out[i]=(val,dict(keys=keys[:i],order=order,delta=[str(Fraction(u,D)) for u in x]))
 return dict(sha256=hashlib.sha256(raw).hexdigest(),determinant_tests=512*len(signs),bases=checked,by_common_rows={i:dict(exact=str(v),bound=ceil(v),witness=w) for i,(v,w) in out.items()})
if __name__=='__main__':print(json.dumps(run(),indent=2))
