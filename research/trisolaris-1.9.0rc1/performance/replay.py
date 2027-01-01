"""Paired timings of one complete labelled orbit, including interval stability."""

import argparse
import gzip
import hashlib
import json
import resource
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "atlas"))
import chain  # noqa: E402
import verify  # noqa: E402


def cpu():
    times = [resource.getrusage(i) for i in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)]
    return sum(t.ru_utime + t.ru_stime for t in times)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    names = ("original", "diagonals", "rust")
    for name in names:
        p.add_argument(name, type=Path)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("-o", "--output", type=Path, required=True)
    args = p.parse_args()
    key = "S0068_7_3_1"
    raw = (ROOT / "atlas/proofs" / (key + ".json.gz")).read_bytes()
    proof = json.loads(gzip.decompress(raw))["witness"]
    verify.ctx.prec = 352
    with args.output.open("x", buffering=1) as f:
        for name in names + names[::-1]:
            chain.NATIVE = getattr(args, name).resolve()
            digest = hashlib.sha256(chain.NATIVE.read_bytes()).hexdigest()
            start = cpu()
            t0 = time.monotonic_ns()
            verify.replay(key, proof, args.workers)
            elapsed = time.monotonic_ns() - t0
            used = cpu() - start
            print(
                json.dumps(
                    dict(
                        backend=name,
                        binary_sha256=digest,
                        record=key,
                        archive_sha256=hashlib.sha256(raw).hexdigest(),
                        workers=args.workers,
                        cpu_seconds=used,
                        elapsed_ns=elapsed,
                    )
                ),
                file=f,
            )


if __name__ == "__main__":
    main()
