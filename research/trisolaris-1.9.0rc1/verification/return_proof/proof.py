"""Validate a positive-mass, rest-to-rest orbit with a fixed-point Taylor flight."""

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "arb_mass"))
import prove as mass  # noqa: E402
from rational import require  # noqa: E402

FORMAT = "trisolaris.scaled-return.v1"
# Arb precision, point cutoff, tangent cutoff, base radius bits, mesh factor
PROFILES = {
    "compact": (216, 57, 30, 93, ".090"),
    "standard": (224, 66, 36, 103, ".082"),
    "fine": (281, 78, 45, 113, ".078"),
    "exact": (306, 93, 54, 136, ".071"),
    "deep": (320, 108, 61, 166, ".063"),
    "lagrange": (256, 100, 44, 130, ".056"),
}
BINARIES = {"all": "kernel", "events": "events", "bare": "bare", "arb": "arb"}


def fingerprint(raw):
    return hashlib.sha256(raw).hexdigest()


def canonical(obj):
    return json.dumps(obj, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()


def settings(profile, radius, iterations, mass_bits=0):
    require(profile in PROFILES, "unknown profile")
    bits, n, j, base, h = PROFILES[profile]
    radius = base if radius is None else radius
    require(type(radius) is int and 30 <= radius < bits - 16, "invalid radius exponent")
    require(type(iterations) is int and 0 <= iterations <= 4, "invalid correction count")
    require(
        type(mass_bits) is int and (mass_bits == 0 or 12 <= mass_bits < bits - 6),
        "invalid mass exponent",
    )
    return [bits, n, j, radius, h, iterations, mass_bits]


def split(raw):
    rows = raw.splitlines(keepends=True)
    require(
        rows and rows[-1] == "success\n" and all(r.strip() for r in rows), "incomplete result"
    )
    events, approach, proof = [], [], []
    for r in rows:
        if r.startswith("event_"):
            require(not approach, "event order")
            events.append(r)
        elif r.startswith("approach_"):
            approach.append(r)
        else:
            require((not events and not approach) or r == "success\n", "unexpected section")
            proof.append(r)
    return tuple(map("".join, (proof, events, approach)))


def framing(out, events, approach, mode):
    """Only framing checks. Each monitor has its own mathematical audit."""
    require(mode in BINARIES, "bad monitor mode")
    n = out["counts"]["steps"]
    require(
        bool(events) == (mode != "bare") and bool(approach) == (mode in ("all", "arb")),
        "monitor data missing",
    )
    if events:
        lines = events.splitlines()
        top = lines[0].split()
        if top[0] == "event_monitor":
            require(top[:3] == ["event_monitor", "1", str(n)] and len(top) == 5, "event header")
            require(len(lines) == 4 + int(top[4]) and int(top[4]) >= 0, "event count")
            require(
                lines[1].startswith("event_initial ")
                and lines[-2].startswith("event_final ")
                and lines[-1].startswith("event_end "),
                "event endpoints",
            )
            require(
                all(row.startswith(("event_area ", "event_dilation ")) for row in lines[2:-2]),
                "event labels",
            )
        else:
            require(len(lines) == 1 and top[0] == "event_unresolved", "invalid event data")
    if approach:
        lines = approach.splitlines()
        require(lines[0].split()[:2] == ["approach_cover", str(n)], "approach header")
        require(
            lines[-4].startswith("approach_terminal ")
            and all(lines[-3 + i].startswith(f"approach_witness {i} ") for i in range(3)),
            "approach witnesses",
        )
        count = sum(r.startswith("approach_block ") for r in lines)
        blocks = lines[1 : 1 + count]
        nodes = lines[1 + count : -4]
        require(
            len(nodes) == count + 1
            and all(r.startswith(f"approach_node {i} ") for i, r in enumerate(nodes)),
            "approach boundary records",
        )
        require(
            all(r.startswith(f"approach_block {i} ") for i, r in enumerate(blocks)),
            "approach indices",
        )
        require(sum(int(r.split()[2]) for r in blocks) == n, "incomplete approach cover")


def assemble(path, raw, profile, opts, digest, mode):
    values, sha = mass.read_release(path)
    proof, events, approach = split(raw)
    out = mass.assemble(values, sha, opts, profile, proof, digest)
    out.update(format=FORMAT, monitors=mode, event_log=events, approach_log=approach)
    framing(out, events, approach, mode)
    out["record_sha256"] = fingerprint(canonical(out))
    return out


def inspect(path, data):
    require(data["format"] == FORMAT, "wrong format")
    profile = data["profile"]
    require(type(profile) is str and profile in PROFILES, "unknown profile")
    require((data["monitors"] == "arb") == (profile == "lagrange"), "wrong backend")
    params = data["parameters"]
    require(isinstance(params, list) and len(params) == 7, "bad parameters")
    opts = settings(profile, params[3], params[5], params[6])
    out = data["output"]
    require(out.endswith("success\n"), "missing terminal marker")
    raw = out.removesuffix("success\n") + data["event_log"] + data["approach_log"] + "success\n"
    answer = assemble(path, raw, profile, opts, data["native_sha256"], data["monitors"])
    require(canonical(answer) == canonical(data), "record or inputs differ")
    return answer


def prove(path, profile="standard", radius=None, iterations=0, mode="all", mass_bits=0):
    require(mode in BINARIES, "unknown monitor option")
    require(
        (mode == "arb") == (profile == "lagrange"),
        "select --monitors arb with --profile lagrange",
    )
    kernel = HERE / "build" / BINARIES[mode]
    require(kernel.is_file(), "build the selected kernel first")
    values, sha = mass.read_release(path)
    digest = fingerprint(kernel.read_bytes())
    opts = settings(profile, radius, iterations, mass_bits)
    proc = subprocess.run([kernel, *values, *map(str, opts)], capture_output=True, text=True)
    require(proc.returncode == 0, proc.stderr.strip() or "worker failure")
    require(
        sha == fingerprint(path.read_bytes()) and digest == fingerprint(kernel.read_bytes()),
        "input changed",
    )
    return assemble(path, proc.stdout, profile, opts, digest, mode)


def main():
    cli = argparse.ArgumentParser(description=__doc__, epilog=mass.CREDIT)
    cli.add_argument("launch", type=Path)
    target = cli.add_mutually_exclusive_group(required=True)
    target.add_argument(
        "--inspect", type=Path, help="check sealed records, assuming ODE and monitor bounds"
    )
    target.add_argument(
        "--replay", type=Path, help="require identical fresh integration on the same build"
    )
    target.add_argument("-o", "--output", type=Path)
    cli.add_argument("--monitors", choices=BINARIES)
    cli.add_argument("--profile", choices=PROFILES)
    cli.add_argument("--radius-bits", type=int)
    cli.add_argument(
        "--mass-bits",
        type=int,
        help="Half-width 2^-b independently in all masses, or 0 for fixed masses",
    )
    cli.add_argument("--iterations", type=int, choices=range(5))
    args = cli.parse_args()
    try:
        if args.output:
            require(not args.output.exists(), "supply a new output path")
            result = prove(
                args.launch,
                args.profile or "standard",
                args.radius_bits,
                args.iterations or 0,
                args.monitors or "all",
                args.mass_bits or 0,
            )
            with args.output.open("x") as f:
                print(json.dumps(result, indent=2, allow_nan=False), file=f)
        else:
            require(
                all(
                    t is None
                    for t in (
                        args.profile,
                        args.radius_bits,
                        args.iterations,
                        args.monitors,
                        args.mass_bits,
                    )
                ),
                "settings are fixed by the receipt",
            )
            result = inspect(
                args.launch,
                json.loads(
                    (args.inspect or args.replay).read_bytes(), object_pairs_hook=mass.unique
                ),
            )
            if args.replay:
                opts = result["parameters"]
                fresh = prove(
                    args.launch,
                    result["profile"],
                    opts[3],
                    opts[5],
                    result["monitors"],
                    opts[6],
                )
                require(canonical(fresh) == canonical(result), "replay differs")
            else:
                print("Stored dynamics and monitor logs assumed. No integration performed.")
        print("Local inclusion and least labelled period.", result["counts"]["steps"], "steps.")
        print("Monitor data require the separate event and distance audits.")
    except (ArithmeticError, ValueError, TypeError, IndexError, KeyError, OSError) as e:
        raise SystemExit(f"No verified record: {e}") from e


if __name__ == "__main__":
    main()
