"""Verify a bounded sequence of shooting candidates and resume between rows."""

import argparse
import fcntl
import io
import json
import os
import platform
import sys
import tempfile
from collections import Counter
from decimal import Decimal
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = "1"

import certify
import numpy as np
import scipy
from catalogue import unique_object
from certify import CREDIT, digest, encode
from geometry import require

HERE = Path(__file__).resolve().parent
KERNELS = {
    "direct": ("polish", "interval128", "interval192"),
    "segments": ("polish", "segments"),
    "extended": ("polish_extended", "segments_extended"),
    "narrow": ("polish_narrow", "segments_narrow"),
}
ERRORS = (ArithmeticError, RuntimeError, ValueError, KeyError, TypeError, IndexError)


def _software(methods):
    files = [
        HERE / f"{name}.py"
        for name in (
            "batch",
            "certify",
            "binding",
            "catalogue",
            "geometry",
            "contraction",
            "shooting",
            "flows",
        )
    ]
    files += [
        HERE / "build.sh",
        *sorted((HERE / "native").glob("*.cpp")),
        *sorted((HERE / "native").glob("*.hpp")),
    ]
    files += [HERE / "build" / name for method in methods for name in KERNELS[method]]
    return {
        str(path.relative_to(HERE)): digest(path.read_bytes()) if path.is_file() else None
        for path in files
    }


def _save(path, data, *, replace=False):
    """Publish complete files. Only the derived summary can replace a prior file."""
    temp = tempfile.NamedTemporaryFile(dir=path.parent, delete=False)
    try:
        with temp:
            temp.write(data)
            temp.flush()
            os.fsync(temp.fileno())
        if replace:
            os.replace(temp.name, path)
        else:
            os.link(temp.name, path)
    finally:
        Path(temp.name).unlink(missing_ok=True)


def _invalid(token):
    raise ValueError(f"Nonfinite token {token}")


def _compute(raw, key, repeated, methods, workers):
    try:
        require(raw, "Empty input line")
        require(not repeated, "Repeated input bytes in source")
        record = json.loads(
            raw.decode("utf-8"),
            object_pairs_hook=unique_object,
            parse_float=Decimal,
            parse_constant=_invalid,
        )
        certify.validate(record)
    except ERRORS as exc:
        return dict(status="invalid", error=str(exc))

    failures = []
    for method in methods:
        try:
            witness = certify.certify(record, key, method, workers)
            return dict(status="included", witness=witness, failures=failures)
        except ERRORS as exc:
            failures.append(dict(method=method, error=str(exc)))
            reason = str(exc)
            numerical_capacity = reason.startswith("Numerical flight ") and reason.endswith(
                ": capacity"
            )
            if not numerical_capacity and not reason.startswith(
                (
                    "interval128, flight",
                    "interval192, flight",
                    "Strict inclusion failed",
                    "Contraction not established",
                )
            ):
                break
    return dict(status="inconclusive", failures=failures)


def _read(path):
    require(not path.is_symlink() and path.is_file(), f"Missing or unsafe {path.name}")
    return path.read_bytes()


def _load(path):
    raw = _read(path)
    obj = json.loads(raw, object_pairs_hook=unique_object, parse_constant=_invalid)
    require(encode(obj) + b"\n" == raw, f"Changed checkpoint {path.name}")
    return obj


def _checkpoint(path, identity, compute):
    if path.exists() or path.is_symlink():
        item = _load(path)
        payload = item["payload"]
        require(
            payload["identity"] == identity and digest(encode(payload)) == item["sha256"],
            f"Changed checkpoint {path.name}",
        )
    else:
        payload = dict(identity=identity, result=compute())
        item = dict(payload=payload, sha256=digest(encode(payload)))
        _save(path, encode(item) + b"\n")
    return payload["result"], item["sha256"]


def _summary(manifest_key, start, total, outcomes, checksums):
    return dict(
        manifest_sha256=manifest_key,
        start=start,
        processed=len(checksums),
        included=outcomes["included"],
        invalid=outcomes["invalid"],
        inconclusive=outcomes["inconclusive"],
        exhausted=len(checksums) == total,
        checkpoints_sha256=digest(encode(checksums)),
    )


def _run(args, source, single, manifest):
    folder = args.output
    rows = folder / "rows"
    pins = encode(manifest) + b"\n"
    manifest_key = digest(pins)
    require(_read(folder / "manifest.json") == pins, "Source, settings or software changed")
    snapshot = folder / ("source.json" if single else "source.jsonl")
    require(_read(snapshot) == source, "Source snapshot changed")
    require(rows.is_dir() and not rows.is_symlink(), "Missing checkpoint directory")

    def lines():
        return [source] if single else io.BytesIO(source)

    counts = Counter(digest(line.strip()) for line in lines())
    total = sum(counts.values()) - args.start + 1
    require(total > 0, "No input at the requested starting row")
    stop = args.start + min(args.limit, total)
    existing = sorted(rows.glob("*.json"))
    require(len(existing) <= args.limit, "Limit below completed row count")
    require(
        existing
        == [rows / f"{i:08d}.json" for i in range(args.start, args.start + len(existing))],
        "Missing or unexpected row checkpoint",
    )
    summary_path = folder / "summary.json"
    old = _load(summary_path) if summary_path.exists() or summary_path.is_symlink() else None
    sealed = old["processed"] if old is not None else 0
    if old is not None:
        require(0 < sealed <= len(existing), "Truncated batch")
    outcomes = Counter()
    checksums = []
    known = set(folder.glob("*.cert.json"))
    methods = manifest["methods"]
    for i, line in enumerate(lines(), 1):
        if i < args.start:
            continue
        if i >= stop:
            break
        if len(checksums) == len(existing):
            require(not known, "Unexpected certificate in batch directory")
        raw = line.strip()
        key = digest(raw)
        identity = dict(
            row=i, manifest_sha256=manifest_key, input_sha256=key, line_sha256=digest(line)
        )

        def compute():
            result = _compute(raw, key, counts[key] > 1, methods, args.workers)
            require(
                _software(methods) == manifest["software"],
                "Software changed during verification",
            )
            return result

        result, checksum = _checkpoint(rows / f"{i:08d}.json", identity, compute)
        checksums.append(checksum)
        status = result["status"]
        require(status in ("invalid", "inconclusive", "included"), "Unknown row outcome")
        outcomes[status] += 1
        if status == "included":
            certificate = folder / f"{i:08d}.cert.json"
            witness = result["witness"]
            require(
                witness["input_sha256"] == key and witness["method"] in methods,
                "Witness identity mismatch",
            )
            data = encode(witness) + b"\n"
            if certificate in known:
                require(_read(certificate) == data, f"Changed certificate {certificate.name}")
                known.remove(certificate)
            else:
                # Recover an interruption between the checkpoint and its export.
                require(
                    len(checksums) > sealed and len(checksums) >= len(existing),
                    f"Missing certificate {certificate.name}",
                )
                _save(certificate, data)
        if len(checksums) == sealed:
            require(
                old == _summary(manifest_key, args.start, total, outcomes, checksums),
                "Batch summary mismatch",
            )
    require(not known, "Unexpected certificate in batch directory")
    require(args.source.read_bytes() == source, "Source changed during verification")
    summary = _summary(manifest_key, args.start, total, outcomes, checksums)
    if old != summary:
        _save(summary_path, encode(summary) + b"\n", replace=old is not None)
    return summary


def run(args):
    require(
        args.start >= 1 and args.limit >= 1 and 1 <= args.workers <= 32,
        "Use positive start and limit and 1 to 32 workers",
    )
    methods = ["direct", "extended"] if args.method == "auto" else [args.method]
    source = args.source.read_bytes()
    single = args.source.suffix.lower() == ".json"
    require(
        source and (1 if single else sum(1 for _ in io.BytesIO(source))) >= args.start,
        "No input at the requested starting row",
    )
    manifest = dict(
        format="trisolaris.batch.v1",
        input_sha256=digest(source),
        single_object=single,
        start=args.start,
        methods=methods,
        workers=args.workers,
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        software=_software(methods),
    )
    folder = args.output
    require(not folder.is_symlink(), "Unsafe batch directory")
    path = folder / "manifest.json"
    if not args.resume:
        folder.mkdir()
        (folder / "rows").mkdir()
        _save(folder / ("source.json" if single else "source.jsonl"), source)
        _save(path, encode(manifest) + b"\n")
    with path.open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return _run(args, source, single, manifest)


def main():
    parser = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    parser.add_argument("source", type=Path, help="Candidate JSONL or one .json object.")
    parser.add_argument("-o", "--output", required=True, type=Path, help="Batch directory.")
    parser.add_argument(
        "--limit", type=int, required=True, help="Cumulative row count from --start."
    )
    parser.add_argument(
        "--start", type=int, default=1, help="First physical line, starting at 1."
    )
    parser.add_argument("--resume", action="store_true", help="Continue a matching batch.")
    parser.add_argument("--workers", type=int, default=2, help="Flight threads (1–32).")
    parser.add_argument(
        "--method",
        choices=(*KERNELS, "auto"),
        default="auto",
        help="Default auto tries direct and retries interval failures with extended.",
    )
    summary = run(parser.parse_args())
    print(encode(summary).decode())
    return int(bool(summary["invalid"] or summary["inconclusive"]))


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (*ERRORS, OSError) as exc:
        print(f"Batch stopped: {exc}", file=sys.stderr)
        sys.exit(2)
