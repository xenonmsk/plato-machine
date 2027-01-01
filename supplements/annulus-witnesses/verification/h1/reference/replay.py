"""Reproduce the two GMP certificates and reject two modified negative controls."""

import argparse
import hashlib
import json
import os
import resource
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
DIGEST = "4be1a5d6381a9970fa54763597de3a4a24a18e452aec86c938393790b1998068"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def replay():
    raw = (HERE / "verify.cpp").read_bytes()
    require(hashlib.sha256(raw).hexdigest() == DIGEST, "changed reference")
    cxx = os.environ.get("CXX", "c++")
    includes = []
    libs = ["-lgmpxx", "-lgmp"]
    if os.environ.get("GMP_DIR"):
        p = Path(os.environ["GMP_DIR"])
        includes = ["-I" + str(p / "include")]
        libs = [str(p / "lib" / name) for name in ("libgmpxx.a", "libgmp.a")]
    results = {}
    with TemporaryDirectory() as d:
        path = Path(d) / "verify.cpp"
        binary = Path(d) / "verify"
        for name, eight, point, old, new, negative in [
            ("eight-center", 1, 1, "", "", None),
            ("eight-box", 1, 0, "", "", None),
            ("other-center", 0, 1, "", "", None),
            ("other-box", 0, 0, "", "", None),
            ("lower-ceiling", 0, 1, "k=501;", "k=500;", "2000*H.r"),
            ("shift-time", 0, 1, "4.996808042752604996", "4.996808042752604997", "u*4<radius"),
            ("within-radius", 0, 1, "4.996808042752604996537", "4.996808042752604996538", None),
        ]:
            source = raw.decode()
            if old:
                require(source.count(old) == 1, "mutation not unique")
                source = source.replace(old, new)
            path.write_text(source)
            flags = (["-DEIGHT"] if eight else []) + (["-DPOINT"] if point else [])
            subprocess.run(
                [
                    cxx,
                    "-std=c++17",
                    "-O3",
                    "-UNDEBUG",
                    *includes,
                    *flags,
                    path,
                    *libs,
                    "-o",
                    binary,
                ],
                check=True,
            )
            cp = subprocess.run([binary], cwd=d, text=True, capture_output=True, timeout=600)
            if negative:
                require(
                    cp.returncode != 0
                    and negative in cp.stderr.replace(" ", "")
                    and "PASS" not in cp.stdout,
                    "wrong negative control: " + cp.stderr[:180],
                )
                results[name] = dict(rejected_at=negative)
            else:
                lines = cp.stdout.splitlines()
                require(
                    cp.returncode == 0
                    and len(lines) == 4
                    and lines[3]
                    == f"PASS {1 if point else 4} " + ("2 31" if eight else "2123 501"),
                    "incomplete integration",
                )
                units = []
                for j, line in enumerate(lines[:3]):
                    i, _, val = line.split()
                    require(int(i) == j and int(val) >= 0, "row")
                    units.append(int(val))
                results[name] = dict(status=lines[-1], units=units)
            print(name, results[name].get("status", "rejected"), flush=True)
    return dict(sha256=DIGEST, denominator=2**240, tests=results)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--save", type=Path)
    opts = p.parse_args()
    result = replay()
    if opts.save:
        with opts.save.open("x") as stream:
            print(json.dumps(result, indent=2), file=stream)
    else:
        require(
            result == json.loads((HERE / "report.json").read_bytes()),
            "reference output mismatch",
        )
