# Rechecking the stored q4 bounds

Use Python 3.9 or later with its standard library. From the folder containing this file, run the command below to execute the single Python example printed on this page. It reads local data only. You can also copy the example to a file and run it in this directory.

~~~sh
python3 -c 'from pathlib import Path; exec(Path("REPLAY.md").read_text(encoding="utf-8").split("~~~python\n",1)[1].split("\n~~~",1)[0])'
~~~

For a byte check, run `shasum -a 256 -c SHA256SUMS` or `sha256sum -c SHA256SUMS`. Keep a trusted copy of the checksum list separately when comparing downloads.

## What the example tests

1. It checks the link between the launch and the primary record, the primary record's canonical digest and the second flight's digest. Each native ball is four hexadecimal integers encoding a midpoint and a nonnegative radius, each a mantissa times two to an exponent.
2. It checks independent mass radii 2⁻²⁰⁰ and strict inclusion of the second shooting cube (radius 2⁻¹³⁰) in the primary cube (radius 2⁻¹²⁰). It computes the normalized period by enclosing the release potential and scaling time, then compares the two period enclosures.
3. For three terminal velocity components with Jacobian J and stored matrix L, it evaluates δ = ‖LJ − I‖∞ and ε = ‖Lv‖∞ at the centre for the residual and over the box for the Jacobian. The inequality δ + ε/r < 1 makes the corrected map a contraction into the cube of radius r. Angular momentum conservation with a nonzero coefficient forces the fourth velocity component to vanish.
4. At each recorded area zero, it tests the crossing derivative and finds the middle body from the signs of dot products. Every one of the seven interior dilation zeros has a nonzero relative velocity component. Assuming the recorded zero list is complete, no intermediate common rest is possible. Time reversal gives a period twice the flight duration. Any smaller labelled period P would force rest at P/2 by reversibility, contradicting the interior test.
5. It reconstructs the full planar return from the primary half-transfer U by time reversal and symplectic inversion. With four neutral multipliers removed, the remaining factors are λ² − zᵢλ + 1. The sum and product of the indices zᵢ follow from the trace and the sum of principal minors of order two. The monic quadratic for z is negative at both −2 and 2. Thus one index is below −2 and the other above 2. Each gives a real reciprocal pair, one expanding and one contracting multiplier.
6. It compares all 64 entries of the two saved planar half-transfers after converting relative coordinates. Entrywise overlap is a consistency check.

## Limits

The checks take the saved enclosures, derivative bounds and event coverage as inputs. They do not integrate the equations, validate Taylor remainders, regenerate the second inclusion, test all auxiliary fields or independently certify coverage between events. The negative shift is read from the report. Its S2 reference, the original search, the comparison archive and the numerical drawing are outside this replay. The two calculations share FLINT/Arb.

A successful run reports the two period numerators with divisor 10³⁰, an inclusion ratio below 0.000351, the complete 68-letter word, the reciprocal-index signs and 64 matching matrix entries.

[Data overview](README.md) · [Credits](LICENSE.md)

## Arithmetic example

~~~python
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from math import isqrt
import json

if not __debug__:
    raise SystemExit("Run without Python optimization to enable the checks.")

def digest(b):
    return sha256(b).hexdigest()

data = Path("trials/exploratory")
seed = (data / "trial-7.json").read_bytes()
flight = (data / "flight.txt").read_bytes()
p = json.loads((data / "proof.json").read_bytes())
summary = json.loads(Path("results.json").read_bytes())
row, = summary["rows"]
s = row["second"]
assert row["source"] == "exploratory" and summary["attempts"]["4"] == ["screen"] * 8
assert p.pop("record_sha256") == row["primary"] == digest(
    json.dumps(p, sort_keys=True, separators=(",", ":")).encode())
assert digest(seed) == p["input_sha256"] and digest(flight) == s["sha256"]
assert json.loads(seed) == dict(p["release"], G=1)
assert p["status"] == "local_interval_inclusion" and p["least_labelled_period"] is True
assert p["parameters"] == [306, 93, 54, 120, ".071", 0, 200]
assert p["output"].endswith("success\n")
a = p["arithmetic"]
raw = {k: v for k, *v in map(str.split, p["output"].splitlines())}
alt = {k: v for k, *v in map(str.split, flight.decode().splitlines())}
assert int(raw["steps"][0]) == p["counts"]["steps"] == row["primary_steps"] == 2169
assert int(alt["steps"][0]) == s["steps"] == 3951

# Closed rational intervals. Products take the extremes of all four corners.
class I:
    def __init__(self, lo, hi=None):
        self.l, self.h = F(lo), F(lo if hi is None else hi)
        assert self.l <= self.h
    def __iter__(self):
        return iter((self.l, self.h))
    def __neg__(self):
        return I(-self.h, -self.l)
    def __add__(self, other):
        b = box(other)
        return I(self.l + b.l, self.h + b.h)
    __radd__ = __add__
    def __sub__(self, other):
        return self + (-other)
    def __rsub__(self, other):
        return -self + other
    def __mul__(self, other):
        values = [x*y for x in self for y in box(other)]
        return I(min(values), max(values))
    __rmul__ = __mul__
    def inv(self):
        assert self.l*self.h > 0
        return I(1/self.h, 1/self.l)
    def sqrt(self):
        scale = 1 << 256
        u, v = (isqrt((x*scale**2) // 1) for x in self)
        return I(F(u, scale), F(v+1, scale))
    def hits(self, other):
        b = box(other)
        return self.l <= b.h and b.l <= self.h
    def sign(self):
        assert not self.hits(0)
        return 1 if self.l > 0 else -1

def box(x):
    return x if isinstance(x, I) else I(x)

def balls(tokens):
    assert len(tokens) % 4 == 0
    for i in range(0, len(tokens), 4):
        u, j, v, k = (int(t, 16) for t in tokens[i:i+4])
        mid, rad = u*F(2)**j, v*F(2)**k
        yield I(mid-rad, mid+rad)

def field(name):
    x, = balls(raw[name])
    return x

# Mass and shooting boxes. The second centre is rounded on a binary grid.
assert row["mass_bits"] == 200 and s["launch"][3:] == ["1", "0.7886", "0.4065", "130", "200"]
assert p["release"]["masses"] == s["launch"][3:6]
dm, r, t = F(2)**-200, F(2)**-120, F(2)**-130
m = [I(F(w)-dm, F(w)+dm) for w in p["release"]["masses"]]
assert len(a["mass_box"]) == 3
for j, M in enumerate(m):
    z = field("mass"+str(j+1))
    assert tuple(M) == tuple(map(F, a["mass_box"][j])) and 0 < z.l <= M.l <= M.h <= z.h
X, Y, H = (I(*a["root_box"][k]) for k in ("x", "y", "half"))
pt = [F(p["release"][k]) for k in ("x", "y", "T")]
pt[2] /= 2
for i, (name, z) in enumerate(zip(("x", "y", "half"), (X, Y, H))):
    center = field(name)
    assert center.l == center.h == z.l + r == z.h - r
    w = round(pt[i] * 2**192)
    assert int(s["launch"][i]) == w
    assert z.l < F(w, 2**192) - t < F(w, 2**192) + t < z.h
assert 0 < F(s["posterior_radius"]) < t and 0 <= s["contraction_upper"] < row["second_scale"]
assert tuple(2*H) == tuple(map(F, a["full_period"])) and Y.l > 0 and H.l > 0

# Binding energy at rest, period at energy -1, separation in the same units.
A, B, C = m
def length(x, y):
    return (x*x+y*y).sqrt()

e = A*B + A*C*length(X+F(1,2), Y).inv() + B*C*length(X-F(1,2), Y).inv()
assert e.l > 0 and e.hits(field("binding_energy"))
period = 2*H*e*e.sqrt()
T = I(*a["T_star"])
assert T.hits(field("T_star")) and T.hits(period)
assert summary["scale"] == 10**30 and row["second_scale"] == 10**34
for z in (T, period):
    assert [z.l*10**30 // 1, -(-z.h*10**30 // 1)] == row["normalized_period"]
assert T.hits(I(*(F(i, 10**34) for i in s["period"])))
assert F("44.557052768446965") < T.l <= T.h < F("44.557052768446975")
assert row["mean_shift"][1] < 0
assert field("distance").l * e.l > F("0.0037")
assert F(s["distance_lower"], 10**34) > F("0.0037")
print("T at energy -1:", *row["normalized_period"], "/ 10^30")

# Contraction of the primary shooting map, using its stored derivatives.
def matmul(a, b):
    return [[sum(x*y for x, y in zip(u, v)) for v in zip(*b)] for u in a]

def norm(M):
    return max(sum(max(-x.l, x.h) for x in b) for b in M)

def matrix(key, n):
    return [[field(f"{key}{i}{j}") for j in range(n)] for i in range(n)]

U = matrix("U", 8)
L = matrix("C", 3)
assert all(x.l == x.h for line in L for x in line)
assert raw["omitted"] == ["1"] and p["counts"]["omitted"] == 1
active = [0, 2, 3]
J = [[-U[i+4][0]-U[i+4][2], -U[i+4][1]-U[i+4][3], field(f"a{i}")] for i in active]
R = matmul(L, J)
for i in range(3):
    R[i][i] -= 1
delta = norm(R)
defect = norm(matmul(L, [[field(f"v{i}")] for i in active]))
assert delta == F(a["contraction"]) and defect == F(a["defect"])
assert delta + defect/r == F(a["inclusion_ratio"]) < 1
assert defect/(1-delta) == F(a["posterior_radius"]) < r
mass_total = A+B+C
lever = A*((B+C)*field("rx") - B*field("sx")) * mass_total.inv()
assert lever.sign() and field("lever").l > 0
print("Primary inclusion ratio below 0.000351:", delta + defect/r < F("0.000351"))

# Read all area and dilation events. Half-flight coordinates are relative to body 3.
header, initial, *events, final, end = map(str.split, p["event_log"].splitlines())
assert header == ["event_monitor", "1", "2169", "0", "41"] and len(events) == 41
assert [initial[0], final[0], end[0]] == ["event_initial", "event_final", "event_end"]
start, stop = (list(balls(v[1:])) for v in (initial, final))
assert all(x.hits(0) for x in start[4:] + stop[4:])
assert all(x.hits(y) for x,y in zip(stop[:4], map(field, ("rx","ry","sx","sy"))))
assert next(balls(end[1:])).hits(H)
word, dilation, last = "", 0, 0
for kind, step, *tokens in events:
    epoch, slope, x, y, u, v, dx, dy, du, dv = balls(tokens)
    assert 0 < int(step) < 2169 and last < epoch.l <= epoch.h < H.l
    last = epoch.h
    if kind == "event_dilation":
        D = A*C*(x*dx+y*dy) + B*C*(u*du+v*dv) + A*B*((x-u)*(dx-du)+(y-v)*(dy-dv))
        assert D.hits(0) and slope.sign() and any(not q.hits(0) for q in (dx,dy,du,dv))
        dilation += 1
        continue
    assert kind == "event_area" and (x*v-y*u).hits(0)
    derivative = dx*v + x*dv - dy*u - y*du
    assert derivative.hits(slope) and derivative.sign() == slope.sign() == (-1)**(len(word)+1)
    dots = [x*(x-u)+y*(y-v), u*(u-x)+v*(v-y), x*u+y*v]
    label, = [i for i, q in enumerate(dots, 1) if q.sign() < 0]
    word += str(label)
assert word == row["half_flight"]["word"] == s["word"] == alt["word"][0]
assert dilation == row["half_flight"]["dilations"] == 7
full = word + word[::-1]
assert full == "32121212121212123"*4 and len(full) == row["events_per_period"] == 68
print("Middle bodies:", full)

# Recover the full planar return from the stored half-map using the mass metric.
G = [[A*(B+C)*mass_total.inv(), -A*B*mass_total.inv()],
     [-A*B*mass_total.inv(), B*(A+C)*mass_total.inv()]]
Gi = [[A.inv()+C.inv(), C.inv()], [C.inv(), B.inv()+C.inv()]]
def paired(metric):
    return [[metric[i%4//2][j%4//2] if i%2 == j%2 and i//4 != j//4 else I(0)
             for j in range(8)] for i in range(8)]
P = matmul(matmul(paired(Gi), list(zip(*U))), matmul(paired(G), U))
trace = sum(P[i][i] for i in range(8))
e2 = sum(P[i][i]*P[j][j] - P[i][j]*P[j][i] for i in range(8) for j in range(i))
sig = trace - 4
prod = e2 - 8 - 4*sig
spec = a["spectrum"]
assert sig.hits(I(*spec["sum_of_indices"])) and prod.hits(I(*spec["product_of_indices"]))
for z in [-2, 2]:
    assert (z*z - sig*z + prod).h < 0
assert spec["classification"] == "unstable" and row["spectrum"] == "two real pairs of opposite signs"
print("One reciprocal index below -2 and one above 2. Stored-data checks passed.")

# Compare all 64 fixed-time entries from the second record with the
# first, using (body 2 - body 1, body 3 - body 1) as the second basis.
V = [list(balls(alt[f"U{i}"])) for i in range(8)]
assert all(len(line) == 8 for line in V)
def lift(block):
    return [[block[i%4//2][j%4//2] if i//4 == j//4 and i%2 == j%2 else 0
             for j in range(8)] for i in range(8)]
Z = lift([[0, -1], [1, -1]])
Zi = lift([[-1, 1], [-1, 0]])
converted = matmul(Z, matmul(V, Zi))
assert all(U[i][j].hits(converted[i][j]) for i in range(8) for j in range(8))
print("64/64 half-map entries overlap after changing coordinates.")
~~~
