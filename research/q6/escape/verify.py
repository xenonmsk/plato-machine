"""Rebuild and replay both enclosures and the rational checks. Python 3.9+, C++17."""
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(flag, label):
    if not flag:
        raise ArithmeticError(label)


def rationals():
    # All thresholds here are dyadic or read as exact rationals.
    C = Q(4, 3)
    d = 8 - C/2
    v = Q(2, 5)
    require(1-6/d > v**2, "speed bootstrap")
    require(1+v**2/3-2/d > 1/C, "binary diameter")
    J = C**2/(v*d**2)
    require(J == Q(10, 121) and Q(39, 256)-J > Q(6, 100)
            and Q(45, 256)+J < Q(27, 100), "angular momentum")
    # Integrate the second-order Taylor remainder of the exterior acceleration.
    err = 3*C*C/(2*d**3) + 9*Q(27, 100)**2/(16*64)
    require(err < Q('0.00741'), "tidal error")
    low, high = Q('0.307'), Q('0.316')
    require(Q(1041, 1024)**2 - 6/Q(523, 64) + err < low, "left face")
    require(Q(33, 32)**2 - 6/Q(1039, 128) - err > high, "right face")
    # e^2 = 1 - (1+w^2/3)*ell^2 for the equal-mass limit ellipse.
    require(1-(1+(Q(9, 8)**2+err)/3)*Q(27, 100)**2 > 0, "eccentricity")
    def arctan_bounds(x):
        terms = [(-1)**k*x**(2*k+1)/(2*k+1) for k in range(10)]
        return sum(terms), sum(terms[:-1])
    a, b = arctan_bounds(Q(1, 5))
    c, e = arctan_bounds(Q(1, 239))
    pi_lo, pi_hi = Q('3.14159'), Q('3.14160')
    require(pi_lo < 16*a-4*e < 16*b-4*c < pi_hi, "Machin identity")
    require(16*(1+low/3)**3 < (pi_lo*Q('1.474'))**2, "lower rate endpoint")
    require(16*(1+high/3)**3 > (pi_hi*Q('1.479'))**2, "upper rate endpoint")
    print("Exact escape inequalities, face separation and rate interval verified.", flush=True)


def parse(lines, h):
    # Every printed enclosure is hexadecimal. Converting a parsed binary64 to Q
    # recovers the exact dyadic value and allows compiler-independent comparisons.
    require(len(lines) == 211 and lines[-1] == "verified", "incomplete proof trace")
    L = Q(841, 4096)
    H = Q(846, 4096)
    d = (H-L)/40
    c, r = Q(3969, 4096), Q(1, 2**18)
    steps = []
    def pair(s):
        require(s.startswith('[') and s.endswith(']'), "bad enclosure")
        a,b = (Q(float.fromhex(v)) for v in s[1:-1].split(','))
        require(a <= b, "reversed interval")
        return (a,b)
    for j in range(42):
        row = lines[j*5:j*5+5]
        values = []
        for name, line in zip(['L', 'b', 'V', 'ell'], row):
            k, v = line.split()
            require(k == name, "wrong quantity")
            values.append(pair(v))
        dist, sep, speed, ell = values
        require(dist[0] > 8 and dist[1] < 9 and sep[1] < 1, "position guard")
        require(speed[0] > 1 and speed[1] < Q(9, 8), "radial guard")
        require(ell[0] > Q(39, 256) and ell[1] < Q(45, 256), "angular guard")
        a,b,ab,bb,hh,nn,word = row[-1].split()
        require(a == 'guard' and b == str(max(2-j,0)), "wrong location")
        expected = (L+(j-2)*d, L+(j-1)*d)
        if j == 0:
            expected = (H,H)
            require(dist[0] > Q(1039, 128) and speed[0] > Q(33, 32), "right speed")
        if j == 1:
            expected = (L,L)
            require(dist[1] < Q(523, 64) and speed[1] < Q(1041, 1024), "left speed")
        require(ab[:2]=='A=' and pair(ab[2:]) == expected, "horizontal coverage")
        require(bb[:2]=='B=' and pair(bb[2:]) == (c-r,c+r), "vertical coverage")
        require(hh[:5]=='step=' and Q(float.fromhex(hh[5:]))==Q(h), "step length")
        require(re.fullmatch("n=[1-9][0-9]*", nn) and int(nn[2:])<=1200, "step count")
        require(word=='word=1232112121212', "physical prefix")
        steps.append(int(nn[2:]))
    return sum(steps)


def main():
    pins={}
    for line in (HERE/'SHA256SUMS').read_text().splitlines():
        digest,k = line.split('  ',1)
        require(k not in pins and k == Path(k).name, "bad index")
        require(hashlib.sha256((HERE/k).read_bytes()).hexdigest()==digest, "modified "+k)
        pins[k]=digest
    require({'model.hpp','chart.hpp','proof.cpp','geometry.py','verify.py'}<=pins.keys(), 'incomplete index')
    rationals()
    subprocess.run([sys.executable, '-IB', HERE/'geometry.py'], check=True)
    cxx = os.environ.get('CXX') or shutil.which('clang++') or 'c++'
    flags = ['-std=c++17', '-O2', '-fno-fast-math', '-ffp-contract=off']
    print(subprocess.check_output([cxx,'--version'], text=True).splitlines()[0], flush=True)
    with tempfile.TemporaryDirectory() as folder:
        binary = Path(folder)/'escape'
        subprocess.run([cxx,*flags,HERE/'proof.cpp','-o', binary], check=True)
        for h in ('.0625', '.09375'):
            run = subprocess.run([binary,h], text=True, stdout=subprocess.PIPE, check=True)
            rows = run.stdout.splitlines()
            total = parse(rows, h)
            # One omitted cell, relabelled final prefix, displaced face and
            # failed lower guard must each independently invalidate the result.
            for tamper in (rows[5:], [x.replace('1232112121212','1232112121211') for x in rows],
                           [x.replace('guard 2','guard 1') for x in rows],
                           ['L [0x1p+3,0x1p+3]'] + rows[1:]):
                try:
                    parse(tamper, h)
                except ArithmeticError:
                    continue
                raise RuntimeError('negative control passed')
            print("step",h,"40 rectangles and 2 faces passed,",total,"steps, 4 controls rejected")
    print("Both finite enclosures and rational checks passed.")


if __name__=='__main__':
    main()
