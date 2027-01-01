"""Rank, shoot and screen related brake orbits from user-supplied Euler seeds."""

from __future__ import annotations

import csv
import hashlib
import itertools
import json
import math
import os
import platform
import tempfile
from collections import Counter, defaultdict
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import scipy

from . import diagnostics, seeds
from .generator import MAX_NODES, _positive

PERIOD_RTOL = 1e-7
SHAPE_ATOL = 1e-7


def add_command(subparsers):
    parser = subparsers.add_parser(
        "discover",
        help="Rank and test related orbits from a local Euler catalogue.",
        description="Screen Euler seeds, try phase pairs and check each converged candidate numerically.",
        epilog="AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2",
    )
    parser.add_argument("seeds", type=Path, help="Euler JSONL, CSV or whitespace table.")
    parser.add_argument("-o", "--output", required=True, type=Path, help="New run directory.")
    parser.add_argument("--max-m", type=int, required=True, help="Largest node count to try.")
    parser.add_argument(
        "--budget",
        type=int,
        required=True,
        help="Total shooting attempts including failures and earlier attempts. Zero screens seeds only.",
    )
    parser.add_argument(
        "--strategy",
        choices=("short", "local"),
        default="short",
        help="First proposal per seed: shortest denominator or smallest predicted amplitude.",
    )
    parser.add_argument("--start", type=int, default=1, help="First seed row, counting from 1.")
    parser.add_argument(
        "--limit-seeds", type=int, default=32, help="Rows to screen (default 32)."
    )
    parser.add_argument("--workers", type=int, default=1, help="Flight threads (1-64).")
    parser.add_argument(
        "--against",
        action="append",
        type=Path,
        default=[],
        help="Compare with a starts CSV or candidate JSONL. Repeatable.",
    )
    parser.add_argument("--resume", action="store_true", help="Continue a matching run.")


def _number(value):
    if type(value) not in (str, float, int) or not math.isfinite(float(value)):
        raise ValueError("Expected a finite real number.")
    return float(value)


def _unique(items):
    record = dict(items)
    if len(record) != len(items):
        raise ValueError("Duplicate keys in input.")
    return record


def _parse_row(line, header, table, index):
    if header is not None:
        values = next(csv.reader([line], strict=True))
        row = dict(zip(header, values, strict=True))
    elif table:
        values = line.split()
        row = dict(zip(["vx", "vy", "T", "T_star"][: len(values)], values, strict=True))
    else:
        row = json.loads(line, object_pairs_hook=_unique)
    if not isinstance(row, dict):
        raise ValueError("Expected one Euler seed per row.")
    periods = [row.pop(k) for k in ("Ts", "T_star") if k in row]
    u, v, period = seeds._read(row)
    scale = (2.5 - 3 * (u * u + v * v)) ** 1.5
    if any(not math.isclose(period * scale, _number(t), rel_tol=1e-8) for t in periods):
        raise ValueError("Inconsistent scale-invariant period.")
    return {"id": str(row.get("id", index)), "vx": u, "vy": v, "T": period}


def _rows(path, start, limit):
    with path.open(encoding="utf-8-sig") as source:
        lines = (line for line in source if line.strip() and not line.lstrip().startswith("#"))
        header = None
        if path.suffix.lower() == ".csv":
            header = next(csv.reader([next(lines, "")]))
            if len(set(header)) != len(header) or not {"vx", "vy", "T"} <= set(header):
                raise ValueError("Expected a CSV header with vx, vy and T.")
        table = path.suffix.lower() not in {".json", ".jsonl", ".ndjson", ".csv"}
        for index, line in itertools.islice(enumerate(lines, 1), start - 1, start - 1 + limit):
            try:
                yield index, _parse_row(line, header, table, index), None
            except (ValueError, csv.Error, TypeError, OverflowError) as exc:
                yield index, None, str(exc)


def _options(item, max_m, *, leaders_only=False):
    """Shortest node count first, then nearest angle on the predicted side."""
    analysis = item["analysis"]
    theta, beta, radius = (analysis[k] for k in ("theta", "beta", "max_radius"))
    direction = 1 if beta > 0 else -1
    for m in range(3, max_m + 1):
        target = m * theta / math.pi
        first = math.ceil(target) if beta > 0 else math.floor(target)
        for ell in range(first, m if beta > 0 else 0, direction):
            r2 = (math.pi * ell / m - theta) / beta
            if r2 > radius**2:
                break
            if r2 <= 0 or math.gcd(m, ell) != 1:
                continue
            for sign in (1, -1) if ell % 2 == 0 and not leaders_only else (1,):
                yield dict(
                    row=item["row"],
                    m=m,
                    ell=ell,
                    sign=sign,
                    radius=math.sqrt(r2),
                    relative_radius=math.sqrt(r2) / radius,
                )
            if leaders_only:
                break


def _prioritized(item, max_m, strategy):
    """Move one proposal to the front without removing either phase sign."""
    stream = _options(item, max_m)
    if strategy == "short":
        yield from stream
        return
    # At fixed m the first coprime numerator has the smallest detuning.
    lead = min(
        _options(item, max_m, leaders_only=True),
        key=lambda p: (p["relative_radius"], p["m"], p["ell"]),
        default=None,
    )
    if lead is None:
        return
    yield lead
    for plan in stream:
        if plan != lead:
            yield plan


def _rounds(eligible, max_m, strategy="short"):
    """Give each active seed one slot per round before trying another angle or sign."""
    streams = [_prioritized(item, max_m, strategy) for item in eligible.values()]
    for batch in itertools.zip_longest(*streams):
        yield sorted(
            (p for p in batch if p),
            key=lambda p: (p["m"], p["relative_radius"], p["row"]),
        )


def _least_rotation(text):
    """Discard all rotations dominated by the first unequal character."""
    n = len(text)
    both = text * 2
    a, b, k = 0, 1, 0
    while max(a, b) < n and k < n:
        if both[a + k] == both[b + k]:
            k += 1
            continue
        if both[a + k] > both[b + k]:
            a += k + 1
            if a == b:
                a += 1
        else:
            b += k + 1
            if a == b:
                b += 1
        k = 0
    i = min(a, b)
    return both[i : i + n]


def symbolic_block(word):
    """Primitive sampled block modulo a cyclic shift, label permutations and reversal."""
    if word is None or word == "":
        return None
    if not isinstance(word, str) or set(word) - set("123"):
        raise ValueError("Expected middle-body labels 1, 2 or 3.")
    block = word[: (word + word).find(word, 1)]
    return min(
        _least_rotation(w.translate(str.maketrans("123", "".join(p))))
        for p in itertools.permutations("123")
        for w in (block, block[::-1])
    )


def _shape(q):
    if (
        not isinstance(q, (list, tuple))
        or len(q) != 3
        or any(not isinstance(p, (list, tuple)) or len(p) != 2 for p in q)
    ):
        raise ValueError("Expected three planar positions.")
    points = [tuple(map(_number, point)) for point in q]
    a, b, c = sorted(math.dist(p, r) for p, r in itertools.combinations(points, 2))
    if a <= 0 or not math.isfinite(c):
        raise ValueError("Invalid brake triangle.")
    return a / c, b / c


@dataclass(frozen=True)
class _Orbit:
    source: str
    period: float
    shapes: tuple
    block: str | None = None

    def __post_init__(self):
        if self.period <= 0 or not 1 <= len(self.shapes) <= 2:
            raise ValueError("Expected positive T_star and one or two brake phases per id.")


def _orbit(record, source):
    if not isinstance(record, dict) or record.get("masses", [1, 1, 1]) != [1, 1, 1]:
        raise ValueError("Expected a candidate with three unit masses.")
    return _Orbit(
        source,
        _number(record["Ts"]),
        (_shape(record["q0"]), _shape(record["q_stop"])),
        symbolic_block(record.get("syzygy")),
    )


def _reference(path, number):
    name = f"reference-{number}"
    with path.open(encoding="utf-8-sig") as source:
        if path.suffix.lower() != ".csv":
            for i, line in enumerate(source, 1):
                if line.strip():
                    yield _orbit(
                        json.loads(line, object_pairs_hook=_unique), f"{name}/line-{i}"
                    )
            return
        table = csv.DictReader(source)
        header = table.fieldnames or []
        if len(set(header)) != len(header) or not {"id", "x", "y", "T_star"} <= set(header):
            raise ValueError("A reference CSV requires id, x, y and T_star.")
        grouped = defaultdict(list)
        for row in table:
            if None in row or not (row.get("id") or "").strip():
                raise ValueError("Expected a reference id and one value per column.")
            shape = _shape([(-0.5, 0), (0.5, 0), (row["x"], row["y"])])
            grouped[row["id"]].append((_number(row["T_star"]), shape, row.get("symmetry")))
        for label, phases in grouped.items():
            period, _, symmetry = phases[0]
            if any(not math.isclose(t, period, rel_tol=1e-12) for t, _, _ in phases):
                raise ValueError(f"Inconsistent T_star within {name}/{label}.")
            shapes = tuple(shape for _, shape, _ in phases)
            if len(shapes) == 1 and symmetry == "equal_by_reversal":
                shapes *= 2
            yield _Orbit(f"{name}/{label}", period, shapes)


def _period_neighbors(orbit, references):
    for other in references:
        if not math.isclose(orbit.period, other.period, rel_tol=PERIOD_RTOL):
            continue
        gap = min(
            max(abs(a - b) for p, q in zip(order, other.shapes) for a, b in zip(p, q))
            for order in (orbit.shapes, orbit.shapes[::-1])
        )
        conflict = bool(orbit.block and other.block and orbit.block != other.block)
        yield dict(
            source=other.source,
            shape_gap=gap,
            shape_match=gap <= SHAPE_ATOL,
            period_gap=abs(orbit.period - other.period),
            phases=len(other.shapes),
            block_conflict=conflict,
        )


def _shoot(seed, plan, workers):
    try:
        candidate = seeds.generate_from_seed(
            seed, plan["m"], plan["ell"], sign=plan["sign"], workers=workers
        )
    except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
        return {"status": "shooting_failed", "reasons": [str(exc)]}
    try:
        report = diagnostics.verify_orbit(candidate)
    except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
        report = {"passed": False, "reasons": [str(exc)]}
    if not report["passed"]:
        status = "verification_failed"
    elif report.get("warnings"):
        status = "needs_review"
    else:
        status = "screened"
    return {
        "status": status,
        "candidate": candidate,
        "verification": report,
    }


def _dump(obj):
    return json.dumps(obj, allow_nan=False, sort_keys=True, separators=(",", ":")) + "\n"


def _digest(path):
    with path.open("rb") as file:
        h = hashlib.sha256()
        for chunk in iter(lambda: file.read(1024 * 1024), b""):
            h.update(chunk)
        return h.hexdigest()


def _manifest(args):
    folder = Path(__file__).parent
    return dict(
        schema=2,
        strategy=args.strategy,
        seeds_sha256=_digest(args.seeds),
        format=args.seeds.suffix.lower(),
        references=[dict(sha256=_digest(p), format=p.suffix.lower()) for p in args.against],
        software={p.name: _digest(p) for p in folder.iterdir() if p.suffix in (".py", ".cpp")},
        environment=dict(
            python=platform.python_version(),
            numpy=np.__version__,
            scipy=scipy.__version__,
            os=platform.system(),
            machine=platform.machine(),
        ),
        start=args.start,
        limit_seeds=args.limit_seeds,
        max_m=args.max_m,
        workers=args.workers,
        shape_atol=SHAPE_ATOL,
        period_rtol=PERIOD_RTOL,
    )


@contextmanager
def _export(path):
    """Replace only a complete view of the underlying journals."""
    with tempfile.NamedTemporaryFile(
        mode="w", encoding="utf-8", dir=path.parent, delete=False
    ) as file:
        tmp = Path(file.name)
        try:
            yield file
            file.flush()
            os.fsync(file.fileno())
            file.close()
            tmp.replace(path)
        finally:
            tmp.unlink(missing_ok=True)


def _checkpoint(file, key, calculate):
    # A completed journal line ends in a newline. Only an interrupted suffix may be retried.
    pos = file.tell()
    line = file.readline()
    if line.endswith(b"\n"):
        entry = json.loads(line)
        if (
            not isinstance(entry, dict)
            or entry.get("key") != key
            or entry.get("sha256")
            != hashlib.sha256(_dump(entry.get("result")).encode()).hexdigest()
        ):
            raise ValueError("Checkpoint mismatch. Use a new output directory.")
        return entry["result"]
    result = calculate()
    digest = hashlib.sha256(_dump(result).encode()).hexdigest()
    if line:
        file.seek(pos)
        file.truncate()
    file.write(_dump(dict(key=key, result=result, sha256=digest)).encode())
    file.flush()
    os.fsync(file.fileno())
    return result


def _analyse(args):
    seen, labels, eligible = {}, set(), {}
    counts = Counter()
    with (args.output / "seeds.jsonl").open("a+b") as journal:
        journal.seek(0)
        for index, seed, reason in _rows(args.seeds, args.start, args.limit_seeds):
            # Reflection in the Euler line changes the sign of vy.
            identity = (seed["vx"], abs(seed["vy"]), seed["T"]) if seed else None

            def scan():
                if seed is None:
                    return {"status": "invalid", "reasons": [reason]}
                if identity in seen:
                    return {"status": "repeated", "first_row": seen[identity]}
                if seed["id"] in labels:
                    return {"status": "invalid", "reasons": ["Ambiguous seed id."]}
                try:
                    analysis = seeds.analyze_seed(seed, workers=args.workers)
                except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
                    analysis = {"eligible": False, "reasons": [str(exc)]}
                return dict(
                    status="eligible" if analysis["eligible"] else "ineligible",
                    analysis=analysis,
                )

            result = _checkpoint(journal, dict(row=index, seed=seed), scan)
            counts[result["status"]] += 1
            if result["status"] in ("eligible", "ineligible"):
                seen[identity] = index
                labels.add(seed["id"])
            if result["status"] == "eligible":
                eligible[index] = dict(row=index, seed=seed, analysis=result["analysis"])
        if journal.read(1):
            raise ValueError("Unexpected seed checkpoints.")
    return eligible, counts


def _discover(args, references):
    eligible, seed_counts = _analyse(args)
    attempts, blocks = Counter(), Counter()
    retained_seeds = set()
    rounds = _rounds(eligible, args.max_m, args.strategy)
    first = next(rounds, [])
    with _export(args.output / "prospects.jsonl") as file:
        for plan in first:
            file.write(_dump(dict(id=eligible[plan["row"]]["seed"]["id"], **plan)))
    plans = itertools.chain(first, itertools.chain.from_iterable(rounds))
    with (
        (args.output / "attempts.jsonl").open("a+b") as journal,
        _export(args.output / "candidates.jsonl") as out,
    ):
        journal.seek(0)
        for i, plan in enumerate(itertools.islice(plans, args.budget), 1):
            seed = eligible[plan["row"]]["seed"]

            def try_plan():
                result = _shoot(seed, plan, args.workers)
                if result["status"] == "screened":
                    orbit = _orbit(result["candidate"], f"attempt-{i}")
                    neighbors = list(_period_neighbors(orbit, references))
                    duplicate = any(
                        r["phases"] == 2 and r["shape_match"] and not r["block_conflict"]
                        for r in neighbors
                    )
                    result.update(
                        status="near_duplicate" if duplicate else "retained",
                        period_neighbors=neighbors,
                        block=orbit.block,
                    )
                return result

            result = _checkpoint(journal, dict(attempt=i, **plan), try_plan)
            attempts[result["status"]] += 1
            if result["status"] == "retained":
                candidate = result["candidate"]
                references.append(_orbit(candidate, f"attempt-{i}"))
                if result["block"]:
                    blocks[result["block"]] += 1
                retained_seeds.add(plan["row"])
                out.write(_dump(candidate))
        if journal.read(1):
            raise ValueError("More checkpoints exist. Resume with the same or a larger budget.")
    summary = dict(
        status="numerical",
        journal_bytes={
            name: (args.output / name).stat().st_size
            for name in ("seeds.jsonl", "attempts.jsonl")
        },
        seeds=seed_counts,
        seeds_with_plans=len(first),
        attempts=attempts,
        total_attempts=sum(attempts.values()),
        budget=args.budget,
        exhausted=next(plans, None) is None,
        retained=attempts["retained"],
        retained_seed_rows=sorted(retained_seeds),
        sampled_blocks=blocks,
    )
    with _export(args.output / "summary.json") as file:
        file.write(_dump(summary))
    return summary


def run(args):
    if os.name != "posix":
        raise ValueError("Use Linux, macOS, or a Linux environment under WSL.")
    import fcntl

    _positive("max_m", args.max_m, MAX_NODES)
    if args.max_m < 3:
        raise ValueError("max_m must be at least 3.")
    if args.budget != 0:
        _positive("budget", args.budget, 2**31 - 1)
    _positive("workers", args.workers, 64)
    _positive("start", args.start, 2**31 - 1)
    _positive("limit_seeds", args.limit_seeds, 2**31 - 1)
    if next(_rows(args.seeds, args.start, 1), None) is None:
        raise ValueError("No seeds in the requested range.")
    manifest = _manifest(args)
    references = []
    for i, path in enumerate(args.against, 1):
        try:
            items = list(_reference(path, i))
            if not items:
                raise ValueError("Empty reference table.")
            references.extend(items)
        except (ValueError, TypeError, KeyError, OverflowError, csv.Error) as exc:
            raise ValueError(f"Invalid comparison file {i}. {exc}") from exc

    path = args.output / "manifest.json"
    if not args.resume:
        args.output.mkdir()
        with _export(path) as file:
            file.write(_dump(manifest))
    with path.open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if json.load(lock) != manifest:
            raise ValueError(
                "Inputs, parameters or software changed. Use a new output directory."
            )
        previous = args.output / "summary.json"
        if previous.exists():
            saved = json.loads(previous.read_text(encoding="utf-8"))
            sizes = saved.get("journal_bytes") if isinstance(saved, dict) else None
            for name in ("seeds.jsonl", "attempts.jsonl"):
                size = sizes.get(name) if isinstance(sizes, dict) else None
                if type(size) is not int or size < 0:
                    raise ValueError("Invalid checkpoint sizes in summary.json.")
                if (args.output / name).stat().st_size < size:
                    raise ValueError("A completed journal was truncated. Restore the run.")
        summary = _discover(args, references)
    print(_dump(summary), end="")
    return int(set(summary["seeds"]) == {"invalid"})
