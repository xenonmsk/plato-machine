"""Exact arithmetic and symbolic controls for Part II and its range supplement.

Run python3 -IB checks.py from any directory. No input files, network or packages.
The interval verification of the eight physical flights is separate.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product, permutations, combinations
from math import comb, isqrt
from random import Random

if not __debug__:
    raise RuntimeError("assertions are required")


def arithmetic():
    # Reciprocal spectral interval on a sum of two one-ended profiles.
    mid = 1 / F("2.28")
    for edge in ("2.26", "2.30"):
        assert abs(1 / F(edge) - mid) < F(".004")
    ratio = F("1.014")
    assert ratio**2 > F(37, 36)
    assert mid - F(".004") * ratio > F(".43")
    assert mid / 6 + F(".004") * ratio < F(".078") < F(".43") / 5
    assert F(".43") * F(29, 30) > F(2, 5)
    assert (28 - 16) * (18 - 16) > 4**2
    assert 17 * 6 < 140
    # Compute both inverse corners independently from their entries.
    inv = []
    for a,b,c in product([56,58], [36,38], [6,8]):
        value = (F(b,a*b-c*c), F(c,a*b-c*c), F(a,a*b-c*c))
        assert min(value)>0
        inv.append(value)
    low = tuple(map(min, zip(*inv)))
    high = tuple(map(max, zip(*inv)))
    assert low == tuple(F(v,2168) for v in (38,6,58))
    assert high == tuple(F(v,1952) for v in (36,8,56))
    def form(M,x,y):
        return M[0]*x*x+2*M[1]*x*y+M[2]*y*y
    amp = F(".43") * F(29,30) * form(low,F(".005"),F(".025"))
    norm = F(37,36) * form(high,F(".007"),F(".030"))
    kappa = F("2.924e-5")
    assert amp == F(160863,21680000000) > F(1,135000)
    assert norm == F(171199,5856000000) < kappa
    assert F(2, 5) * F("140e-12") ** 2 * 135000**4 == F("2.6040609") > 2
    delta = kappa / F("2.26")
    rho = F(1, 77000)
    assert delta * (rho + 1 / rho) < 1
    assert 77000**100 > 2**1623 and 77000 < 135000
    # Retain independent constants needed in the range supplement.
    q2 = F(37, 36) * (F(".007") ** 2 + F(".030") ** 2)
    assert q2/32 < F("3.05e-5")
    assert F("3.05e-5") / F("2.26") * (65536 + F(1,65536)) < 1
    print("Transfer bounds",amp,norm,"and both geometric supersolutions passed.")

    # Compare the exact witness radii, including their binary64 rounding.
    wx, wy = map(F.from_float, map(float.fromhex,
        ("0x1.b7cdfd9d7bdbbp-34", "0x1.12e0be826d695p-29")))
    assert F("1e-10") < wx < F(1, 2**28)
    assert F("2e-9") < wy < F(1, 2**28)
    assert 8 * wy**2 < F("6e-9") ** 2
    assert q2*2*wx**2 < F("4.5e-12")**2
    assert 17**2+175**2 < 176**2
    eps = F("8e-11")
    assert F("180.5e-12") / F("2.26") < eps
    assert F("2.30") * eps**2 == F("1.472e-20") < F("1.48e-20")
    assert kappa*(1+delta)*(2*eps)**2 < F("7.5e-25")
    assert F(".50006") ** 2 + F(".8652") ** 2 < 1
    assert (1 + 2 / F(".99")) ** 2 < 32
    assert 4 * 122 * (12 + 20) == 15616
    assert 8 * 123 + 5 == 989
    ln2_lower = 2 * sum(F(1, (2*j + 1) * 3**(2*j + 1)) for j in range(8))
    upper = F("9.41733216") + F("9.41735052")
    assert upper == F("18.83468268")
    assert ln2_lower / (4 * upper) > F("0.00920040")
    print("Cone, mesh, band and physical rate inequalities passed.")


def parameters():
    L = 1500000 * 38000000
    assert L == 57 * 10**12
    for m, R, q, a, levels, threshold, u, v in (
        (2, 23, F(8, 25), F(79, 200), 7, F(253, 25), F(17, 375), F(17, 700)),
        (1, 65536, F(3, 10), F(69, 100), 4, F(289, 100), F(7, 90), F(7, 160)),
    ):
        assert L**a.numerator < R**(2*m*a.denominator)
        e = F(1)
        for _ in range(levels):
            e += max(F(1), a * e)
        assert m*q*e > threshold
        assert R**threshold.numerator > L**threshold.denominator
        assert (1-q)/(1+2*levels) == u and (1-q)/(4*levels) == v
    assert (F(".01")+F("1.01")/200+F(".01")/40000)/F(".48")**2 < F(1, 2)
    assert 1600 * F(1, 2**16) < F(1, 32)
    print("Both annular rates, the fixed-window variants and projection constants passed.")


def words(n):
    for x in product("01", repeat=n):
        yield "".join(x)


def packets():
    for code, labels, order, target in (
        (0, "3232132", "132", "32132322323123"),
        (1, "3231231", "231", "32132122123123"),
    ):
        tail = "".join(str(order.index(c) + 1) for c in labels)
        packet = tail[::-1] + tail
        assert packet == target and packet.count("1") == 2+2*code
        assert packet[0] == packet[-1] == "3" and "33" not in packet
        yield packet


B = tuple(packets())
A0, A1 = "0100", "0010"


def encode(w):
    return "".join(B[int(s)] for s in w)


def cyclic(w, length):
    assert 0 < length <= len(w)
    expanded = w+w[:length-1]
    return Counter(expanded[j:j+length] for j in range(len(w)))


def ordinary(w, length):
    return Counter(w[j:j+length] for j in range(len(w)-length+1))


def primitive(w):
    return (w+w).find(w, 1) == len(w)


def reflected(w, i, j):
    return w + w[i:len(w)-j][::-1]


def split(x, i, j):
    # Physical half-trip starts with the second half of an X packet
    # and/or stops after the first half of an X packet, as applicable.
    raw = encode(x)
    return raw[7*i:len(raw)-7*j]


def template(w, k, i, j):
    left = int(w[k] != w[k-1]) if k > 0 else 0
    right = int(w[k] != w[k+1]) if k < len(w)-1 else 0
    if k == 0 and i:
        left = right
    if k == len(w)-1 and j:
        right = left
    return int(w[k]), right, left  # rightward arm uses right flag first


def reduced(word):
    stack = []
    for c in word:
        if stack and c==stack[-1]:
            stack.pop()
        else:
            stack.append(c)
    return "".join(stack)


def names_and_histograms():
    # The equality pattern recognizes seams after renaming and reversal.
    total=0
    for letters in permutations("123"):
        for bits in words(3):
            renamed=encode(bits).translate(str.maketrans("123","".join(letters)))
            for record in (renamed,renamed[::-1]):
                for shift in range(len(record)):
                    word=record[shift:]+record[:shift]
                    c=word+word[:3]
                    seams=[i for i in range(len(word)) if c[i]==c[i+1] and c[i]!=c[i+3]]
                    assert seams==[i for i in range(len(word)) if (i+shift)%14==13]
                    total+=1
    # In a raw table of length 14*l the aligned rows contain 33 at 14 and 15.
    for n in range(3,8):
        for bits in words(n):
            raw=encode(bits)
            for ell in (2,3):
                table=cyclic(raw,14*ell)
                recovered=Counter()
                for w,count in table.items():
                    if w[13:15]=="33":
                        u="".join(str(B.index(w[i:i+14])) for i in range(0,len(w),14))
                        recovered[u]+=count
                assert recovered==cyclic(bits,ell)
    for n in range(2,8):
        for w in words(n):
            for i,j in product((0,1),repeat=2):
                full=reflected(w,i,j)
                half=split(w,i,j)
                assert [l+1 for l,(a,b) in enumerate(zip(half,half[1:])) if a==b]==list(range(7,len(half),7))
                record = encode(full)
                assert half+half[::-1] == record[7*i:] + record[:7*i]
                if primitive(full) and len(full)%2==0:
                    assert full[:len(full)//2]!=full[len(full)//2:]
    assert 265%7!=0
    print("Packet seams under renaming, reversal and shift:",total)


def comparisons():
    total = 0
    for length in range(2, 10):
        for last in "01":
            values = sorted((w+last for w in words(length-1)), key=lambda w: w[::-1])
            for idx, u in enumerate(values):
                for v in values[idx+1:]:
                    k = max(j for j in range(length) if u[j] != v[j])
                    assert u[k] == "0" and v[k] == "1"
                    s, a, b = template(u, k+1, 0, 0)
                    z, d, e = template(v, k+1, 0, 0)
                    assert s == z and a == d and b == s and e == 1-s
                    # (-1)^s multiplies the difference across flags 0,1.
                    assert (1 if b == 0 else -1) * (-1)**s == 1
                    for t in range(k+2, length):
                        assert template(u, t, 0, 0) == template(v, t, 0, 0)
                    total += 1
    assert A0[::-1] < A1[::-1] and A0[-2:] != A1[-2:]
    print("Ordered pairs and signed suffix transitions:", total)


def axes_and_weights():
    starts = set()
    good = bad = histogram_pairs = 0
    reduced_tests=0
    for d in range(22, 34):
        for p in (0, 1):
            i, j = (1, 0) if d % 2 else (p, p)
            starts.add((i, j, p))
            n = (d+i+j)//2
            m = n-6
            groups = {}
            for v in words(m):
                u = str(p) + v + "0"
                k = 2*(u.count("1")+1)-i*p
                assert len(u) == n-4 and v.count("1") == (k+i*p)//2-1-p
                assert k % 2 == p
                for a in (A0, A1):
                    x = u + a[::-1]
                    w = reflected(x, i, j)
                    raw = split(x, i, j)
                    assert len(w) == d and w.count("1") == k and len(raw) == 7*d
                    if d<=26:
                        expect={ (0,0):"", (0,1):"2132", (1,0):"2323123", (1,1):"2123123" }
                        assert reduced(raw)==expect[d%2,k%2]
                        reduced_tests+=1
                    assert all(w[t] == w[(i-1-t) % d] for t in range(d))
                    y = encode(w)
                    assert raw + raw[::-1] == y[7*i:] + y[:7*i]
                    assert y.count("1") == 2*d+2*k
                    assert primitive(y) == primitive(w)
                    for t in range(len(u)):
                        assert template(u, t, i, 0) == template(x, t, i, j)
                    for t in range(4):
                        s, ar, al = template(a, t, j, 0)
                        assert (s, al, ar) == template(x, n-1-t, i, j)
                    if not primitive(w):
                        t = (w+w).find(w, 1)
                        prefix = w[:d//4+1]
                        assert t <= d//2 and d % t == 0
                        assert all(prefix[min(z%t, (i-1-z)%t)] == w[z] for z in range(d))
                        bad += 1
                        continue
                    good += 1
                    # Numerical sample with ell=2 and R=3, classified at u only.
                    key = (a, u[:3], u[-3:], tuple(sorted(ordinary(u, 3).items())))
                    if key in groups and histogram_pairs < 220*(d-21):
                        p_w, p_raw = groups[key]
                        assert cyclic(p_w, 3) == cyclic(w, 3)
                        assert cyclic(encode(p_w), 28) == cyclic(y, 28)
                        assert ordinary(p_raw, 28) == ordinary(raw, 28)
                        histogram_pairs += 1
                    else:
                        groups[key] = (w, raw)
    assert len(starts) == 4 and good > 0 and bad > 0 and histogram_pairs > 0
    # A repeated diagonal in a cross table would not be a least-period witness.
    w = "001000"
    assert primitive(reflected(w, 0, 0))
    assert not primitive(reflected(w + w[::-1], 0, 0))
    print("Parity and primitivity checks:", good, "primitive,", bad, "excluded.")
    print("Pairs with common raw and binary tables checked:", histogram_pairs)
    print("Reduced words in all four parity classes:",reduced_tests)


def trees(R):
    """Directed cofactor via exact sparse rational elimination."""
    n = 2**(R-1)
    rows = []
    for v in range(1,n):
        r = Counter({v:2})
        r.subtract([(2*v)%n, (2*v+1)%n])
        rows.append({j-1:F(x) for j,x in r.items() if j and x})
    det = F(1)
    for i, row in enumerate(rows):
        pivot = row[i]
        assert pivot>0
        det *= pivot
        for other in rows[i+1:]:
            mult = other.pop(i,0)/pivot
            if mult:
                for j, x in row.items():
                    if j>i:
                        y=other.get(j,0)-mult*x
                        if y:
                            other[j]=y
                        else:
                            other.pop(j,None)
    assert det == 2**(n-R)
    return int(det)


def tree_test():
    # The number of walks can also be found by listing all strings for R=3.
    t, R = 2,3
    target = Counter({w:t for w in words(R)})
    h = sum(ordinary("00"+x+"00",R) == target for x in words(14))
    assert h == trees(R)*comb(4,2)*comb(3,2)**3 == 324
    for R in range(2,6):
        n = 2**(R-1)
        ntrees = 0
        for chosen in product([0,1],repeat=n-1):
            # Reject a directed cycle away from the root, including loops.
            reach = {0}
            for v in range(1,n):
                local = set()
                while v not in reach and v not in local:
                    local.add(v)
                    v = (2*v+chosen[v-1]) % n
                if v not in reach:
                    break
                reach.update(local)
            else:
                ntrees += 1
        assert ntrees == trees(R)
    print("Cofactors, exhaustive trees through R=5, and 324 small Euler walks passed.")


def tree_sample(R,seed):
    # Grow a tree towards the root in reverse. Each new edge starts
    # at an unassigned vertex and leads to a vertex already connected.
    random = Random(seed)
    pending = ["0"*(R-1)]
    visited = set(pending)
    result = {}
    while pending:
        head = pending.pop(random.randrange(len(pending)))
        for b in "01":
            tail = b+head[:-1]
            if tail not in visited:
                pending.append(tail)
                visited.add(tail)
                result[tail] = head[-1]
    assert len(result)==2**(R-1)-1
    return result


def shorter_walk(R, t, seed):
    root = "0"*(R-1)
    lists = [z for z in words(2*t) if z.count("1") == t]
    valid = [z for z in lists if z[-1] == "0"]
    root_options = [z for z in lists if z.startswith("0"*(R-2)) and z[-1] == "1"]
    assert len(valid) == {4: 462, 5: 10}[R]
    assert len(root_options) == {4: 126, 5: 1}[R]
    ends = tree_sample(R,seed)
    data = {}
    for j,s in enumerate(words(R-1)):
        line = valid[(seed+7*j) % len(valid)]
        data[s] = line if ends.get(s,"0") == "0" else line.translate(str.maketrans("01","10"))
    data[root] = root_options[seed % len(root_options)]
    where, word, counts = root, root, Counter()
    for _ in range(t*2**R):
        letter = data[where][counts[where]]
        counts[where] += 1
        where = where[1:] + letter
        word += letter
    assert where == root and all(counts[s] == 2*t for s in data)
    assert ordinary(word, R) == Counter({x: t for x in words(R)})
    u = word[R-3:]
    assert u[:R] == "0"*R and u[-R:] == "1"+root
    assert len(u) == 98 and u.count("1") == 48
    assert ordinary(u, R)["0"*R] == t-(R-3)
    return u


def examples203():
    d, k = 203, 98
    assert d*7 == 1421 and {t for t in range(1, d) if d % t == 0} == {1, 7, 29}
    assert 1+29//2 == 15
    drop = 6*2**15
    totals = [comb(96, 48), trees(4)*comb(9, 4)*comb(11, 5)**7, trees(5)*comb(5, 3)**15]
    for total, bound in zip(totals, (8*10**13,95*10**9,14*10**8)):
        assert total-drop > bound**2
    print("At 1,421 syzygies, floors of the three certified square roots:")
    print(*(isqrt(n-drop) for n in totals))
    lo = 2*((d-k)*F("9.41733204")+k*F("9.41735040"))
    hi = 2*((d-k)*F("9.41733216")+k*F("9.41735052"))
    assert lo == F("3823.44040680") and hi == F("3823.44045552")
    assert hi-lo < F("4.9e-5")
    assert d*F("7.5e-25") < F("1.6e-22")
    assert d*F("1.48e-20") / 77000**2 < F("5.1e-28")
    for R,t in ((4,6), (5,3)):
        data = [shorter_walk(R, t, j) for j in range(10)]
        assert len(set(data)) == len(data)
        for a in (A0, A1):
            base = None
            for u in data:
                x = u+a[::-1]
                w = reflected(x, 1, 0)
                assert len(w) == d and w.count("1") == k
                raw = encode(w)
                half = split(x, 1, 0)
                assert Counter(raw) == Counter({"1": 2*d+2*k, "2": 6*d, "3": 6*d-2*k})
                assert Counter(half + half) == Counter(raw)
                signature = cyclic(w, R), ordinary(half, 14*(R-1)), cyclic(raw, 14*(R-1))
                if base is None:
                    base = signature
                assert base == signature
    print("All three bounds at 1421 events and 40 ordered-list walks passed.")


def walk(seed):
    # Test the 128-vertex case with nonconstant final bits.
    root = "0"*7
    endings = [x for x in words(6) if x.count("1") == 3]
    fixed = [x for x in endings if x[-1] == "0"]
    assert len(endings) == 20 and len(fixed) == 10
    ends = tree_sample(8,seed)
    data = {}
    for j,s in enumerate(words(7)):
        line = fixed[(seed+7*j) % len(fixed)]
        data[s] = line if ends.get(s,"0") == "0" else line.translate(str.maketrans("01","10"))
    data[root] = endings[seed % 20]
    where, u, counts = root, root, Counter()
    for _ in range(768):
        letter = data[where][counts[where]]
        counts[where] += 1
        where = where[1:] + letter
        u += letter
    assert where == root and all(counts[s] == 6 for s in data)
    assert ordinary(u, 8) == Counter({x: 3 for x in words(8)})
    return u


def example():
    d, k = 1558, 770
    assert 7*d == 10906
    total = comb(6, 3) * comb(5, 3)**127
    assert total == 2 * 10**128
    total *= trees(8)
    assert total == 2**121 * 10**128
    remainder = total - 2*d*2**(d//4 + 1)
    assert remainder > (16*10**81)**2
    print("At 10,906 syzygies, floor of the certified square root:")
    print(isqrt(remainder))
    lo = 2*((d-k)*F("9.41733204")+k*F("9.41735040"))
    hi = 2*((d-k)*F("9.41733216")+k*F("9.41735052"))
    assert lo == F("29344.43491104") and hi == F("29344.43528496")
    assert F("1.48e-20")*d/77000**4 < F("6.6e-37")
    assert F("7.5e-25")*d/77000**4 < F("3.4e-41")
    data = [walk(s) for s in range(20)]
    assert len(set(data)) == len(data)
    for a in (A0, A1):
        base = None
        for u in data:
            assert u[:7] == u[-7:] == "0"*7 and len(u) == 775
            x = u+a[::-1]
            w = reflected(x, 0, 0)
            assert (len(w), w.count("1")) == (d, k)
            raw = encode(w)
            signature = cyclic(w, 8), ordinary(encode(x), 98), cyclic(raw, 98)
            if base is None:
                base = signature
            assert base == signature
    print("Finite example and 40 ordered-list walks with both kinds of raw tables passed.")


def local_correction():
    # A nonlinear cycle with exact zero minimizer. Each block equals
    # (h(x)+h(y))/2 + w*f(x)*f(y) on [-1,1]^2. All quantities are
    # dimensionless after scaling the permitted site error U to one.
    a,b = F("2.28"), F(".004")
    kappa = F("2.924e-5")
    delta = kappa / F("2.26")
    def h(x):
        return a*x*x/2+b*x**3/3
    def f(x):
        return x+x*x/4
    # Diagonal shift <= |w|*5/8; off-diagonal <= |w|*9/4.
    err = b+kappa/3*(F(5,8)+F(9,4))
    assert a/2-err>F("1.13") and a/2+err<F("1.15")
    signs = set()
    tested = 0
    d = 5
    for couplings in [(1,)*d,(-1,)*d,(1,-1,1,-1,1)]:
        w = [s*kappa/3 for s in couplings]
        for z in product(map(F,(-1,0,1)),repeat=d):
            cost = sum(h(z[i])+w[i]*f(z[i])*f(z[(i+1)%d]) for i in range(d))
            assert 0<=cost<=d*F("1.15")
            lo=hi=cost
            for i,zi in enumerate(z):
                m=w[i-1]*f(z[i-1])+w[i]*f(z[(i+1)%d])
                # Enclose the constrained one-site minimum by probing at -m/a
                # and bounding the residual loss by strong convexity.
                x=-m/a
                assert abs(x)<1
                val=h(x)-h(zi)+m*(f(x)-f(zi))
                grad=a*x+b*x*x+m*(1+x/2)
                lo+=val-grad**2/(2*F("2.26"))
                hi+=val
            assert -kappa*d <= -hi <= -lo <= kappa*d*(1+2*delta)
            if hi<0:
                signs.add(-1)
            if lo>0:
                signs.add(1)
            tested += 1
    assert signs == {-1,1}
    print("Nonlinear one-site corrections, both signs of the remainder:",tested)


def weighted_model():
    """Exact tests of the length used by the one-site correction.

    Here the scalar block on edge i of a cycle has diagonal curvature
    1.14 at both ends, mixed derivative m, and linear coefficients
    -(2*s[i+1]-1)/2 on its left and -(2*s[i-1]-1)/2 on its right.
    Shape is measured in units of epsilon. The reference is zero.
    The shots for the physical problem are separate.
    """
    a = F(228,100)
    m = F(29,10**6)
    kappa = F("2.924e-5")
    rho = F(1,77000)
    delta = kappa / F("2.26")
    assert a-2*m>1 and m<kappa

    def solve(rhs,cycle):
        # Dense rational system for the finite model, no floating-point data.
        n = len(rhs)
        A = [[a if i==j else m if abs(i-j)==1 or (cycle and abs(i-j)==n-1)
              else F(0) for j in range(n)] for i in range(n)]
        y = list(map(F,rhs))
        for i in range(n):
            for j in range(i+1,n):
                if A[j][i]:
                    q = A[j][i]/A[i][i]
                    y[j] -= q*y[i]
                    for k in range(i,n):
                        A[j][k] -= q*A[i][k]
        for j in reversed(range(n)):
            y[j] = (y[j]-sum(A[j][k]*y[k] for k in range(j+1,n)))/A[j][j]
        return y

    def compare(word,ell):
        n = len(word)
        r = (ell-3)//2
        w = list(map(int,word))
        f = [F(w[j-1]+w[(j+2)%n]-1) for j in range(n)]
        y = solve(f,True)
        def cost(q):
            return sum(a*x*x/2+m*x*q[j-1]-x*f[j] for j,x in enumerate(q))
        assert max(map(abs,y))<1
        assert all(a*y[j]+m*(y[j-1]+y[(j+1)%n])==f[j] for j in range(n))
        z = [solve([f[k%n] for k in range(j-r+1,j+r)],False)[r-1] if r else F(0)
             for j in range(n)]
        U = 2*rho**r
        assert max(abs(x-t) for x,t in zip(y,z))<=U
        g = [a*v+m*(z[j-1]+z[(j+1)%n])-f[j] for j,v in enumerate(z)]
        C = cost(z)-sum(x*x/(2*a) for x in g)
        assert 0<=cost(z)-cost(y)<=F("1.15")*n*U**2
        assert -n*kappa*U**2<=cost(y)-C<=n*kappa*(1+2*delta)*U**2
        return C,cost(y)/2

    for ell in (4,6,8,10):
        n = 2*ell+4
        def separated(p):
            return "1"+"0"*(p-1)+"1"+"0"*(n-p-1)
        w,v,t = map(separated,(ell-1,ell,ell+1))
        assert cyclic(w,ell-1)==cyclic(v,ell-1)
        assert cyclic(w,ell)!=cyclic(v,ell)==cyclic(t,ell)
        assert cyclic(v,ell+1)!=cyclic(t,ell+1)
        x,y,z = [compare(row,ell) for row in (w,v,t)]
        assert x[0]!=y[0]==z[0] and y[1]!=z[1]
    print("Exact cyclic model, common corrected costs but distinct minimized values at lengths 4, 6, 8, 10.")


def greedy_test():
    sample = 0
    for xs in combinations(range(15),5):
        chosen = []
        for x in xs:
            if not chosen or x>=chosen[-1]+4:
                chosen.append(x)
        assert all(sum(y<=x<y+4 for y in chosen)==1 for x in xs)
        assert all(y-x>=4 for x,y in zip(chosen,chosen[1:]))
        sample+=1
    # A column may be constant. Quadratic profiles F_i(y)=(y-i)^2-i^2/2
    # and F_A(y)=y^2 yield P(i,A)=0. F_B(y)=(y-1)^2 gives 1/2-i.
    columns = [(0,F(1,2)-j) for j in range(25)]
    diffs = [x-y for x,y in columns]
    assert all(v>u for u,v in zip(diffs,diffs[1:]))
    print("Greedy interval samples and a constant-column control:",sample)


def difference_circuits():
    # Exhaust every reserved suffix at three different bit densities.
    count = 0
    for R in range(1,5):
        root = "0"*R
        alpha = root+"1"+root+"0"
        beta = alpha[::-1]
        q = R+3
        for j in (1,2,3):
            M = (4*2**R*q)*(2 if j==2 else 4)
            h = M//2 if j==2 else j*M//4
            assert min(h,M-h)//(4*2**R)==q
            z = M-h-2**R*q
            assert R+z > 2**R*q+2*R+1
            L = M+R
            d,k = 2*(L+len(alpha)),2*(h+1)
            common = None
            for extra in words(q-R):
                tail = extra+root
                # Multiplicities left after taking the reserved zero loops.
                edges = Counter({s:q for s in words(R+1)})
                edges["1"*(R+1)] += h-2**R*q
                edges.subtract(ordinary(tail,R+1))
                assert min(edges.values())>0
                stack = [root]
                result = []
                while stack:
                    u = stack[-1]
                    for b in "01":
                        if edges[u+b]>0:
                            edges[u+b] -= 1
                            stack.append(u[1:]+b)
                            break
                    else:
                        result.append(stack.pop())
                result.reverse()
                assert not any(edges.values()) and result[0]==root and result[-1]==tail[:R]
                mid = "".join(s[-1] for s in result[1:])
                u = root+"0"*z+mid+tail[R:]
                assert len(u)==L and u[-q:]==tail and u.count("1")==h
                for a in (alpha,beta):
                    w = u+a[::-1]
                    full = reflected(w,0,0)
                    assert primitive(full) and len(full)==d and full.count("1")==k
                    # Compare all extremal-length tables for both endings
                    # simultaneously and across all suffix choices.
                    half=encode(w)
                    signature = (ordinary(u,R+1),cyclic(full,R+1),
                                 ordinary(half,14*R),cyclic(half+half[::-1],14*R))
                    if common is None:
                        common=signature
                    assert signature==common
                    count+=1
    print("Reserved suffixes, both endings and common raw tables, half-trips:",count)


def scalar_profiles():
    # Exact reversible quadratic block V_s(y,z) =
    # c(y^2+z^2)/2 - m*y*z - b_s(y+z). This is an analytical control.
    c,m,b=F("1.14"), F("2.8e-5"), F("2e-5")
    lam,delta=F(1,135000),F("2.924e-5")/F("2.26")
    lower=F(2,5)*F("140e-12")**2
    upper=(3*b)**2 / F("2.26")
    def profile(w):
        a,p,g=F(0),F(0),F(0)
        for letter in w:
            x=b*int(letter)
            den=a+c
            a,p,g=c-m*m/den,x+m*(p+x)/den,g-(p+x)**2/(2*den)
            assert F("1.13")<a<F("1.15")
        return a,p,g
    def joined(u,v):
        a,p,g=u
        x,t,h=v
        return g+h-(p+t)**2/(2*(a+x))
    def common(u,v):
        return next((i for i,(a,b) in enumerate(zip(u,v)) if a!=b),min(len(u),len(v)))
    for R in range(1,5):
        alpha="0"*R+"1"+"0"*(R+1)
        beta=alpha[::-1]
        A,B=profile(alpha),profile(beta)
        def value(u):
            x=profile(u)
            return joined(x,A)-joined(x,B)
        def brake(x):
            return x[1]/x[0]
        margin=F("1.13")*(brake(A)-brake(B))**2/4
        assert margin>0
        for t in (1,2,3):
            assert brake(profile((beta+alpha)*t))==brake(A)
            assert brake(profile((alpha+beta)*t))==brake(B)
            assert value((beta+alpha)*t)<-margin<margin<value((alpha+beta)*t)
        # Repetition fixes the free brake. With the other ending attached,
        # the minimizing cost difference can still change.
        assert value((beta+alpha)*2)!=value(beta+alpha)
        histories = ["0"*R+v for v in words(5)]
        measurements = [value(w[::-1]) for w in histories]
        for i,j in combinations(range(len(histories)),2):
            r=common(histories[i],histories[j])
            gap=measurements[j]-measurements[i]
            assert lower*lam**(r+R-2)<gap<=upper*delta**(r+R-2)
        for w in histories:
            assert abs(value(w[::-1])-value(("1"+w[::-1])))<=upper*delta**(len(w)+R-2)
    print("Exact scalar profiles, signs and two-sided cylinder estimates passed.")


def thin_clusters():
    # Failure of an unadjusted two-range test with a collinear pair of anchors.
    a, b = (0, 0), (1, 0)
    p, q = (F(1, 3), F(1, 9)), (F(1, 3), -F(1, 9))
    def squared(x, y):
        return sum((u-v)**2 for u, v in zip(x, y))
    assert p != q and all(squared(p, x) == squared(q, x) for x in (a, b))
    # In the two-range proof a second anchor lies in the first-bin part.
    assert squared(q, p) > 0
    for top, bottom in ((8, 25), (3, 10)):
        for n in range(24, 121):
            s = (top*n+bottom-1)//bottom
            m = n-s-11
            assert (m+1)//2+4 < 2*s
            samples = []
            for bits in ("0"*m, "1"*m, ("01"*m)[:m]):
                w = "00100"+bits[:m//2]+"100"+bits[m//2:]+"001"+"0"*s
                assert len(w) == n and primitive(reflected(w, 0, 0))
                samples.append(w)
            for u in samples:
                for v in samples:
                    cyc = reflected(u+v[::-1], 0, 0)
                    assert primitive(cyc) == (u != v)
    print("Range anchors, the long-run spacer and the excluded diagonal passed.")


if __name__ == "__main__":
    arithmetic()
    parameters()
    tree_test()
    local_correction()
    weighted_model()
    greedy_test()
    comparisons()
    names_and_histograms()
    axes_and_weights()
    examples203()
    example()
    thin_clusters()
    difference_circuits()
    scalar_profiles()
    print("All arithmetic and symbolic controls passed. Run the flight certificate separately.")
