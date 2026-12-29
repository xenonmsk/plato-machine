"""Re-integrate a chain or construct a new relative-coordinate Arb witness."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import flint
from chain import NATIVE, enclose, ensure, from_archive, identify, initial, polish, read, write
from evidence import inspect
from flint import ctx

PROFILES = {
    "standard": ((234, 74, 39, 0.081), 119),
    "fine": ((232, 83, 46, 0.070), 128),
    "deep": ((296, 88, 51, 0.072), 153),
    "archive": ((212, 58, 34, 0.064), 92),
}
CREDIT = (
    "Plato machine (by Konstantin Maltsev). AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2."
)


def unique(pairs):
    result = {}
    for k, v in pairs:
        ensure(k not in result, "repeated JSON key")
        result[k] = v
    return result


def bad(_):
    raise ValueError("Nonfinite JSON number")


def parse(raw):
    return json.loads(raw, object_pairs_hook=unique, parse_constant=bad)


def evidence(path, row=1):
    if path.suffix == ".gz":
        ensure(row == 1, "One row per archive")
        data = path.read_bytes()
        return parse(gzip.decompress(data)), data, True
    with path.open("rb") as f:
        for i, line in enumerate(f, 1):
            if i == row:
                raw = line.strip()
                return parse(raw), raw, False
    raise ValueError("Missing input row")


def fingerprint(raw):
    return hashlib.sha256(raw).hexdigest()


def run(record, raw, legacy, workers, profile, replay=None, full_arb=False):
    ctx.prec = 432 if legacy else 352
    ensure(1 <= workers <= 32, "Worker count outside 1..32")
    if replay is None:
        if legacy:
            nodes, energy = from_archive(record)
        else:
            base, energy = initial(record)
            nodes = polish(base, energy, workers, profile == "deep")
        cfg, exponent = PROFILES[profile]
    else:
        ensure(replay["input_sha256"] == fingerprint(raw), "Different input")
        receipt = replay["witness"]
        ensure(receipt["precision"] == ctx.prec, "Unexpected precision")
        cfg = tuple(receipt["profile"])
        exponent = receipt["radius_exponent"]
        ensure(type(exponent) is int and 32 <= exponent <= 225, "Radius exponent out of range")
        ensure(
            len(cfg) == 4
            and all(type(i) is int for i in cfg[:3])
            and 96 <= cfg[0] <= 640
            and 16 <= cfg[1] <= 110
            and 8 <= cfg[2] <= cfg[1]
            and 0.005 <= cfg[3] <= 0.15,
            "Profile out of range",
        )
        nodes = [[read(z) for z in row] for row in receipt["center"]]
        ensure(1 <= len(nodes) <= 512 and all(len(z) == 6 for z in nodes), "Bad centre")
        energy = read(receipt["energy"])
        ensure(energy < 0, "Nonnegative energy")
        full_arb = replay["backend"] == "arb-lagrange"
    balanced = not replay or replay["witness"]["stability"]["order"] == "balanced"
    result = enclose(
        nodes, energy, cfg, exponent, workers, full_arb=full_arb, balanced=balanced
    )
    record_link = identify(result, record) if legacy else inspect(result, record)
    outcome = dict(
        credit=CREDIT,
        format="trisolaris.chain-replay.v1",
        input_sha256=fingerprint(raw),
        backend="arb-lagrange" if full_arb else "arb-scaled",
        native_sha256=fingerprint(NATIVE.read_bytes()),
        python_flint=flint.__version__,
        flint=flint.__FLINT_VERSION__,
        witness=result,
        link=record_link,
    )
    if replay is not None:
        # Compare legacy metadata without modifying the original archive.
        if replay.get("credit") == CREDIT.replace("machine", "Machine", 1):
            replay = dict(replay, credit=CREDIT)
        ensure(outcome == replay, "The new proof or its environment differs from the record")
    return outcome


def main():
    p = argparse.ArgumentParser(description=__doc__, epilog=CREDIT)
    p.add_argument("input", type=Path)
    p.add_argument("--row", type=int, default=1)
    p.add_argument("--profile", choices=tuple(PROFILES))
    p.add_argument("--workers", type=int, default=1)
    p.add_argument(
        "--full-arb", action="store_true", help="Use the all-Arb Taylor–Lagrange verifier"
    )
    p.add_argument("--replay", type=Path)
    p.add_argument("-o", "--output", type=Path)
    opt = p.parse_args()
    ensure(opt.row > 0, "One-based row required")
    ensure(opt.output or opt.replay, "Supply a new output path or a replay witness")
    ensure(not opt.output or not opt.output.exists(), "Output exists")
    ensure(
        not opt.replay or not (opt.profile or opt.full_arb),
        "The replay specifies its own method",
    )
    r, raw, legacy = evidence(opt.input, opt.row)
    profile = opt.profile or ("archive" if legacy else "standard")
    replay = parse(opt.replay.read_bytes()) if opt.replay else None
    proof = run(r, raw, legacy, opt.workers, profile, replay, opt.full_arb)
    if opt.output:
        write(opt.output, proof)
    print(
        json.dumps(
            dict(
                status=proof["witness"]["status"],
                nodes=len(proof["witness"]["center"]),
                linear=proof["witness"]["stability"]["result"],
                replayed=bool(opt.replay),
            )
        )
    )


if __name__ == "__main__":
    try:
        main()
    except (ArithmeticError, ValueError, IndexError, KeyError, TypeError, OSError) as exc:
        raise SystemExit("Inconclusive: " + str(exc))
