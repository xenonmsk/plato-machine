"""Recompute a post-trial enclosure using scaled Taylor series and a moving frame."""

import argparse
import json
import os
import shlex
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from transfer import LIB, digest, proof, require

SOURCE = LIB / "return_proof"
KERNEL_SHA = "8e926d9e74e9e7b8a61ca17bdb5d2d0a6f5ebe42cc7e08bae26f0da90f9af3a5"
FRAME_SHA = "a9e97f22237f85ca2d87599a04615a114035619d1dc2795dd57b03a802330f8f"


def build(work):
    """Compose the existing local scaled solver with the existing frame update."""
    source = SOURCE / "kernel.cpp"
    require(
        digest(source) == KERNEL_SHA and digest(SOURCE / "frame.hpp") == FRAME_SHA,
        "source digest",
    )
    text = source.read_text()
    for old, new in [
        ('#include "weighted.hpp"', '#include "weighted.hpp"\n#include "frame.hpp"'),
        ("#ifdef ALL_ARB\n    Frame frame(tr);\n#endif", "    Frame frame(tr);"),
        (
            "tr.accumulated = tr.chain.append(local * tr.accumulated_initial());",
            "tr.accumulated = frame.append(local);\n        ++tr.chain.steps;",
        ),
    ]:
        require(text.count(old) == 1, "kernel interface changed")
        text = text.replace(old, new)
    wrapped = work / "variant.cpp"
    wrapped.write_text(text)
    binary = work / "kernel-frame"
    flags = [
        "-std=c++17",
        "-O3",
        "-fno-fast-math",
        "-ffp-contract=off",
        "-Xclang",
        "-fexperimental-max-bitint-width=768",
        "-DTRISOLARIS_DIAGONALS",
        "-DWITH_EVENTS",
        "-DWITH_APPROACH",
        "-DAPPROACH_NODES",
        f"-I{SOURCE}",
    ]
    if os.environ.get("FLINT_PREFIX"):
        prefix = Path(os.environ["FLINT_PREFIX"])
        flags += [f"-I{prefix / 'include'}"]
        libs = [f"-L{prefix / 'lib'}", "-lflint", "-lmpfr", "-lgmp"]
    else:
        libs = shlex.split(
            subprocess.check_output(["pkg-config", "--cflags", "--libs", "flint"], text=True)
        )
    subprocess.run(
        [os.environ.get("CXX", "clang++"), *flags, str(wrapped), *libs, "-o", str(binary)],
        check=True,
    )
    return binary


def calculate(launch, profile, radius):
    opts = proof.settings(profile, radius, 0, 0)
    values, before = proof.mass.read_release(launch)
    with TemporaryDirectory() as temp:
        binary = build(Path(temp))
        result = subprocess.run(
            [binary, *values, *map(str, opts)], capture_output=True, text=True
        )
        require(result.returncode == 0, result.stderr)
        require(before == digest(launch), "changed inputs")
        return proof.assemble(launch, result.stdout, profile, opts, digest(binary), "all")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("launch", type=Path)
    p.add_argument("--profile", choices=["exact", "deep"], default="exact")
    p.add_argument("--radius", type=int, default=157)
    p.add_argument("-o", type=Path, required=True)
    a = p.parse_args()
    require(not a.o.exists(), "use a new file")
    fresh = calculate(a.launch, a.profile, a.radius)
    with a.o.open("x") as f:
        print(json.dumps(fresh, indent=2), file=f)


if __name__ == "__main__":
    main()
