"""Independent Cartesian arithmetic for the observation formulas. Standard library only."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from itertools import combinations
import json

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
src = Path(__file__).with_name("launches.json").read_bytes()
assert sha256(src).hexdigest() == "2b970c8f7d107eb3ccfcdd157566258501732ef102ecfdf0651ea7ca9a719042"
for rec in json.loads(src):
    z, S, w = rec["section"], rec["scale"], rec["word"]
    assert rec["status"] == "certified_existence" and z["alpha"] == [0, 0]
    a, b = [F(x, S) for x in z["lambda_interval"]]
    if a == b == F(1, 2):
        assert z["beta"][0] > 0
        repeat = False
    else:
        assert F(27968, 100000) < a <= b < F(27969, 100000)
        assert z["beta"] == [0, 0]
        repeat = True
    block = w[-1] + w[:2]
    assert (block[0] == block[2]) == repeat
    print(rec["case"], block, "defect" if repeat else "cyclic")

# q are barycentric collinear coordinates. t is sqrt(3) times the
# infinitesimal rotation in the two Jacobi slots, not a velocity in spacetime.
def test(d, a, b):
    q = (-1-d/3, 2*d/3, 1-d/3)
    t = (d-1, F(2), -d-1)
    I = sum(x*x for x in q)
    assert sum(t)==sum(q)==sum(x*y for x,y in zip(q,t))==0
    assert sum(x*x for x in t)==3*I
    g = [F(0)]*3
    U = H = 0
    for i,j in combinations(range(3),2):
        r = q[j]-q[i]
        U += 1/r
        g[i] += 1/r**2
        g[j] -= 1/r**2
        H += 2*(t[j]-t[i])**2/r**3
    c2 = (2*(U-1)-I*(a*a+3*b*b))/(3*I)
    assert c2>0 and F(133,100)<=U<=F(401,100)
    v = [a*x+b*y for x,y in zip(q,t)]
    Up = sum(x*y for x,y in zip(v,g))
    Upp = sum(x*x for x in g)
    for i,j in combinations(range(3),2):
        Upp += (2*(v[j]-v[i])**2-c2*(t[j]-t[i])**2)/(q[j]-q[i])**3
    Y = I*(Up+a*U)
    D = sum(x*y for x,y in zip(t,g))
    assert Y==I*b*D
    predicted = U**2+D**2/3+2*a*a*I*U-4*a*Y+H*I*(b*b-c2/2)
    assert I*Upp==predicted
    if d:
        assert D!=0 and Y/(I*D)==b
    else:
        assert D==0 and H==36
        assert (I*Upp-U**2-2*a*a*I*U+H*(U-1-I*a*a/2)/3)*2/(3*H*I)==b*b
    return (I,2*I*a,2*U-4,2*Up,2*Upp)

for i in range(-5,6):
    for j in range(-2,3):
        for k in range(-2,3):
            assert test(F(i,10), F(j,8), F(k,8))==test(F(-i,10), F(j,8), F(-k,8))
s = test(F(0),F(0),F(1,8))
t = test(F(0),F(0),F(1,4))
assert s[:4]==t[:4] and s[4]!=t[4]
print("Cartesian identity and reflection checks passed")
print("Local equal-spacing ambiguity through order three:", s, t)
