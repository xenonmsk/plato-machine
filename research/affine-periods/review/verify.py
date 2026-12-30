#!/usr/bin/env python3
"""Offline verification of the finite claims. Run with Python 3.10 or newer."""
import argparse
import ast
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
from fractions import Fraction

HERE = Path(__file__).resolve().parent
SRC = HERE / "checks"
REF = HERE / "expected"


def require(condition, label):
    if not condition:
        raise ValueError(label)


def passed(label):
    print("PASS", label, flush=True)


def python_check(name, target):
    out = subprocess.check_output([sys.executable, "-IB", str(SRC / name)], cwd=HERE)
    expected = (REF / target).read_bytes()
    require(out.splitlines() == expected.splitlines(), name)
    passed(name)
    return out.decode()


def calculate(cc, path, name):
    exe = path / "program"
    text = SRC / name
    subprocess.run([cc, "-std=c17", "-Wall", "-Wextra", "-O3", str(text), "-o", str(exe)],
                   cwd=path, check=True)
    return subprocess.check_output([str(exe)], cwd=path, text=True).splitlines()


def basic():
    primes = [p for p in range(2, 2214) if all(p % d for d in range(2, math.isqrt(p) + 1))]
    product = math.prod(primes)
    require((len(primes), primes[-1], len(str(product)), product.bit_length()) ==
            (330, 2213, 933, 3097), "primorial")
    # The first odd prime is at position 1 in this zero-based list.
    S = sum(Fraction(1, p) for p in primes[5:100])
    require(0 < S < 1 and 18108 <= 2911/(1-S) < 18109, "cover")
    passed("330 primes, 933 digits, 3097 bits, odd-position bound 18108")
    origin = python_check("CHECK-ORIGIN.py", "origin-controls.txt")
    origins, contacts = origin.splitlines()
    require([t[-1] for t in ast.literal_eval(origins.split(" ", 1)[1])] == [52,21,12,3,3],
            "backwards elimination")
    require([t[1] for t in ast.literal_eval(contacts.split(" ", 1)[1])] == [7,8,10,6,5],
            "contact counts")
    prefix = python_check("CHECK-PREFIX.py", "prefix-controls.txt")
    require("global worst 435 bits 1601" in prefix, "middle parameters")
    data = json.loads(python_check("CHECK-BOUNDS.py", "bound-controls.json"))
    require([t["bits"] for t in data["date"]] == [1960,1765,1834,1684,1818],
            "denominators at index 4096")
    require(data["covers"][-1]["Rcap"] == 36223, "parameter cap")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cc", default="cc", help="C compiler, GCC or Clang")
    ap.add_argument("--mode", choices=["basic","main","alternative","all"], default="all")
    opt = ap.parse_args()
    basic()
    if opt.mode == "basic":
        print("Partial check only. Both large scans were skipped.")
        return
    rank = json.loads((REF/"rank-controls.json").read_text())
    rows = [json.loads(s) for s in (REF/"residue-controls.jsonl").read_text().splitlines()]
    require(len(rank)==len(rows)==2, "record counts")
    b = rank[1]
    require([b[k] for k in ("K","row_count","failure_count","sum_steps","maxR","max",
                             "row_FNV1a64")] == [100,36220,0,3815210871,18,174980,
                                                "35487914b994310b"], "rank records")
    require([sum(t[k] for t in rows) for k in ("pairs","raw","cover","fail","steps")] ==
            [730950,14743,716207,0,5709954704], "spectrum records")
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        folder = Path(tmp)
        if opt.mode in ("all", "main"):
            result = calculate(opt.cc, folder, "CHECK-RESIDUES.c")
            require([json.loads(t) for t in result]==rows, "spectrum output")
            passed("CHECK-RESIDUES.c 730950 pairs, no failures")
            result = calculate(opt.cc, folder, "CHECK-RANK.c")
            require([json.loads(t) for t in result]==rank, "rank output")
            passed("CHECK-RANK.c 36220 parameters, no failures")
        if opt.mode in ("all", "alternative"):
            result = calculate(opt.cc, folder, "alternate.c")
            require(len(result)==5, "alternative record count")
            for i, rec in enumerate(rows):
                witness = rec["worst"]
                expect = [rec[k] for k in ("raw","cover","steps","digest")]
                expect += [witness[k] for k in ("R","p","clock")]
                require(result[2*i].split()==list(map(str,expect)), "alternative spectrum")
                require(list(map(int,result[2*i+1].split()))==witness["hits"], "hit array")
            expect = [b[k] for k in ("sum_steps","row_FNV1a64","maxR","max")]
            require(result[-1].split()==list(map(str,expect)), "alternative rank")
            passed("alternate.c Euclidean gcd, direct residues and largest-prime sieve")
    if opt.mode=="all":
        python_check("CHECK-CONTROLS.py", "local-controls.txt")
        python_check("CHECK-INDEPENDENT.py", "controls.txt")
    print("Completed", opt.mode)


if __name__ == "__main__":
    main()
