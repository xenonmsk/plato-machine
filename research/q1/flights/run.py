#!/usr/bin/env python3
"""Build and replay the eight-flight certificate using only the standard library."""
import argparse
from fractions import Fraction
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
INPUTS = [f"data/arc{i:03b}.dat" for i in range(8)]


def require(ok, reason):
    if not ok:
        raise RuntimeError(reason)


def word(text):
    """Exact nearest-even binary64 word. These inputs are zero or normal."""
    x = Fraction(text)
    sign = int(text.startswith("-")) << 63
    if not x:
        return sign
    a, b = abs(x.numerator), x.denominator
    power = a.bit_length() - b.bit_length()
    if a << max(0, -power) < b << max(0, power):
        power -= 1
    require(-1022 <= power <= 1023, "input out of range")
    scale = 52 - power
    a <<= max(scale, 0)
    b <<= max(-scale, 0)
    q, r = divmod(a, b)
    require(2**52 <= q < 2**53, "bad exponent")
    q += int(2*r > b or (2*r == b and q % 2 == 1))
    # A rounded significand of 2**53 carries into the exponent.
    payload = ((power + 1022) << 52) + q
    require(payload < 2047 << 52, "overflow")
    return sign | payload


def reference(data, path):
    with path.open("w", encoding="ascii") as target:
        for name in INPUTS:
            entries = data[name].decode("ascii").split()
            for token in entries[4:]:
                print(word(token), file=target)


SOURCES = ["cert.cpp", "validate.hpp", "proof.hpp", "spectrum.hpp", "controls.hpp", "run.py"]


def authenticate():
    """Pin the exact artifact bytes. A local manifest is not a signature."""
    names = set(SOURCES + INPUTS)
    files = {}
    for line in (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, name = line.split()
        require(name in names and name not in files, "unexpected manifest entry")
        files[name] = (ROOT / name).read_bytes()
        require(sha256(files[name]).hexdigest() == digest, f"checksum mismatch for {name}")
    require(set(files) == names, "incomplete manifest")
    return files


def build(options, work):
    cxx = options.cxx
    version = subprocess.check_output([cxx, "--version"], text=True).splitlines()[0]
    flags = ["-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror", "-fno-fast-math"]
    if "clang" in version.lower():
        flags.extend(["-ffp-model=strict", "-fdenormal-fp-math=ieee"])
    elif "g++" in version or "GCC" in version:
        flags.extend(["-frounding-math", "-fno-unsafe-math-optimizations"])
    else:
        raise RuntimeError("select clang++ or g++ with --cxx")
    flags.append("-ffp-contract=off")
    if options.alternate:
        flags.append("-DFLIGHT_NEXTAFTER")
    if options.sanitize:
        flags.extend(["-fsanitize=undefined", "-fno-sanitize-recover=undefined"])
    print(version, flush=True)
    print("flags", *flags, flush=True)
    executable = work / "validate"
    environment = dict(os.environ, TMPDIR=str(work), CLANG_MODULE_CACHE_PATH=str(work/"modules"))
    subprocess.run([cxx, *flags, "cert.cpp", "-o", executable],
                   env=environment, cwd=work, check=True)
    if options.controls:
        test = subprocess.run([cxx, "-std=c++17", "-ffast-math", "-fsyntax-only", "cert.cpp"],
                              env=environment, cwd=work, text=True, capture_output=True)
        require(test.returncode != 0 and "unsafe floating-point mode" in test.stderr,
                "fast-math control failed")
        print("  rejected fast-math build", flush=True)
    return executable


def file_controls(work, executable, originals):
    """Regenerate reference numbers for each mutation, bypassing the hash check."""
    def rejected(name, trial, reason=None, use_original_reference=False):
        for path in INPUTS:
            (work / path).write_bytes(trial[path])
        reference(originals if use_original_reference else trial, work / "trial.words")
        proc = subprocess.run([executable, "data", "trial.words"], cwd=work,
                              capture_output=True, text=True)
        require(proc.returncode == 2 and proc.stderr.startswith("certificate rejected: ")
                and "validated" not in proc.stdout and (reason is None or reason in proc.stderr),
                f"unexpected control result for {name}, exit {proc.returncode}, {proc.stderr}")
        print("  rejected", name, flush=True)

    first = INPUTS[0]
    for name, index, value, reason in [
        ("exit signs", 3, "5", "header"),
        ("insufficient Taylor order", 2, "2", "header"),
        ("zero shape radius", 8, "0", "shape radii"),
        ("over-wide shape", 8, "1e-5", "shape radii"),
        ("negative node radius", 22, "-1e-12", None),
        ("chart index", 12, "3", "chart index"),
        ("zero regular duration", 13, "0", "reference duration"),
        ("reversed regular duration", 13, "-0.1", "reference duration"),
        ("changed terminal chart", 12+18*122, "1", "terminal change of chart"),
        ("reversed regular coordinate", 14, "-1.3102551131079272", None),
        ("underfunded shooting radius", 22, "1e-16", "shooting inclusion"),
        ("shifted terminal momentum", -7, "0.00005", "shooting inclusion"),
    ]:
        tokens = originals[first].decode("ascii").split()
        require(tokens[index] != value, "ineffective control")
        tokens[index] = value
        trial = dict(originals)
        trial[first] = (" ".join(tokens) + "\n").encode("ascii")
        rejected(name, trial, reason)
    trial = dict(originals)
    trial[first] += b"0\n"
    rejected("trailing value", trial, "trailing data")
    trial = dict(originals)
    trial[first] = trial[first].replace(b"1e-10", b"1.1e-10", 1)
    rejected("mismatched binary64 readback", trial, "input number", True)
    trial = dict(originals)
    x, y = INPUTS[2:4]
    trial[x], trial[y] = trial[y], trial[x]
    rejected("two valid sheets interchanged", trial, "shared rectangle")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cxx", default="clang++", help="C++17 compiler, default clang++")
    parser.add_argument("--alternate", action="store_true", help="nextafter and reversed convolutions")
    parser.add_argument("--controls", action="store_true", help="also run adversarial tests")
    parser.add_argument("--sanitize", action="store_true", help="enable undefined behavior sanitizer")
    options = parser.parse_args()
    files = authenticate()
    with tempfile.TemporaryDirectory(prefix="eight-flights-") as path:
        work = Path(path).resolve()
        (work / "data").mkdir()
        for name, contents in files.items():
            (work / name).write_bytes(contents)
        reference(files, work / "input.words")
        executable = build(options, work)
        command = [executable, "data", "input.words"]
        if options.controls:
            command.append("--controls")
        result = subprocess.run(command, cwd=work, text=True, stdout=subprocess.PIPE)
        print(result.stdout, end="", flush=True)
        require(result.returncode == 0 and result.stdout.endswith("validated\n")
                and result.stdout.count("arc ") == 8
                and "sheets 8 tubes 15616 rows 40 signs 80 spectrum pairs 4\n" in result.stdout,
                "incomplete certificate")
        if options.controls:
            file_controls(work, executable, files)
    print("eight-flight replay passed", flush=True)


if __name__ == "__main__":
    main()
