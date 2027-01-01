"""Load one representative of each indexed physical return at energy −1."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import sys
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MANIFEST = "5e39a2d4fb937bbbf17a7251532550cf9f36e36c42d969996ce3b645766b4e94"
BASE = "a4aa50f62779f44d5192a3a9bddc68fdc075e019"
V = "verification/"
SPEC = V + "annulus_spectrum/sample/"
PAIRS = ((0, 1), (0, 2), (1, 2))
COUNTS = {"equal": 38, "asym": 36, "cancel": 10, "s2": 13, "distinct": 2}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def pinned(path, digest):
    raw = path.read_bytes()
    if sha(raw) != digest:
        raise ValueError(f"Changed source: {path.name}")
    return raw


PINS = json.loads(pinned(HERE / "sources.json", MANIFEST))
LIB = V + "arb_mass/rational.py"
pinned(ROOT / LIB, PINS[LIB])
sys.path.insert(0, str((ROOT / LIB).parent))
from rational import Interval as I  # noqa: E402
from rational import require  # noqa: E402


def source(name):
    raw = pinned(ROOT / name, PINS[name])
    if name.endswith(".csv"):
        return list(csv.DictReader(io.StringIO(raw.decode("utf8"))))
    return json.loads(raw)


@dataclass(frozen=True)
class Orbit:
    name: str
    family: str
    masses: tuple[I, ...]
    q: tuple[tuple[I, I], ...]
    v: tuple[tuple[I, I], ...]
    period: I
    winding: tuple[int, int, int]
    momentum: I
    thickness: I | None
    plane: str | None
    normal: I | None
    block: str
    repeats: int
    sources: dict[str, int | None]
    replay: tuple[str, ...]


def potential(q, masses):
    return sum(
        masses[i]
        * masses[j]
        / sum((x - y).square() for x, y in zip(q[i], q[j], strict=True)).sqrt()
        for i, j in PAIRS
    )


def invariants(masses, q, v):
    triples = list(zip(masses, q, v, strict=True))
    for j in (0, 1):
        require(sum(m * x[j] for m, x, _ in triples).contains(0), "mass centre")
        require(sum(m * u[j] for m, _, u in triples).contains(0), "linear momentum")
    kinetic = sum(m * (vx.square() + vy.square()) / 2 for m, _, (vx, vy) in triples)
    energy = kinetic - potential(q, masses)
    spin = sum(m * (x * vy - y * vx) for m, (x, y), (vx, vy) in triples)
    return energy, spin


def verify_state(row):
    require(
        row.period.lo > 0 and len(row.masses) == 3 and all(m.lo > 0 for m in row.masses),
        "physical domain",
    )
    energy, spin = invariants(row.masses, row.q, row.v)
    require(energy.contains(-1) and spin.overlaps(row.momentum), "failed inertial cross-check")
    require(set(row.block) <= set("123") and row.block and row.repeats > 0, "invalid syzygies")


def signed(n):
    return ("m" if n < 0 else "p") + str(abs(n))


def hierarchical(family, d, refs, replay, normal=None):
    if family == "cancel":
        p, n = d["p"], d["n"]
        masses = (I(1), I(1), I(*d["mass"]))
    else:
        require(d["G"] == 1 and d["energy"] == -1, "normalization")
        p, n, n2 = d["winding_12_13_23"]
        require(n == n2, "outer winding")
        masses = tuple(I(m) for m in d["masses"])
    if family == "equal":
        q = tuple(tuple(I(*b) for b in vec) for vec in d["positions"])
        v = tuple(tuple(I(*b) for b in vec) for vec in d["velocities"])
    else:
        q = tuple((I(*x), I(0)) for x in d["x"])
        v = tuple((I(0), I(*y)) for y in d["vy"])
    require(q[0][0].hi < q[1][0].lo and q[1][0].hi < q[2][0].lo, "initial alignment")
    if family == "cancel":
        # This is imposed algebraically, independently of rounding in the export.
        spin = I(0)
    elif family == "asym":
        spin = I(*d["angular_momentum"])
    else:
        spin = sum(x * vy for (x, _), (_, vy) in zip(q, v, strict=True))
    labels = "-".join(map(str, d["masses"])) + "-" if family == "asym" else ""
    name = f"{family}-{labels}{p}-{signed(n)}"
    return Orbit(
        name,
        family,
        masses,
        q,
        v,
        I(*d["period"]),
        (p, n, n),
        spin,
        I(*d["thickness"]),
        "elliptic" if normal is not None else None,
        normal,
        "21",
        p - n,
        refs,
        replay,
    )


def equal():
    table = SPEC + "spectrum.csv"
    tangent = SPEC + "tangent.json"
    spec = {(int(s["p"]), int(s["n"])): (i, s) for i, s in enumerate(source(table))}
    flights = {r["root"]: (i, r) for i, r in enumerate(source(tangent))}
    require(len(spec) == 38 and len(flights) == 46, "wrong spectral sample")
    inputs = [
        (V + "annuli/sample/launches.json", V + "annuli/sample/receipts.json"),
        (SPEC + "initial-states.json", SPEC + "new-quarters.json"),
    ]
    for launches, quarters in inputs:
        receipts = {r["sha256"]: (i, r) for i, r in enumerate(source(quarters))}
        for i, d in enumerate(source(launches)):
            key = d["source_quarter_sha256"]
            j, root = receipts[key]
            k, tan = flights[key]
            p, n, _ = d["winding_12_13_23"]
            require(
                sha(root["raw"].encode()) == key and sha(tan["raw"].encode()) == tan["sha256"],
                "receipt digest",
            )
            require(
                root["inputs"] == tan["profile"] == [p, n, 80, 112]
                and d["masses"] == [1, 1, 1],
                "launch profile",
            )
            h, s = spec.pop((p, n))
            bands = [
                I(s[f"full_index_{mode}_lo"], s[f"full_index_{mode}_hi"]) for mode in "ABC"
            ]
            require(
                all(b.abs_upper() < 2 for b in bands)
                and all(not a.overlaps(b) for a, b in combinations(bands, 2)),
                "spectral classification",
            )
            normal = I(s["frequency_C_lo"], s["frequency_C_hi"])
            refs = {launches: i, quarters: j, table: h, tangent: k}
            yield hierarchical(
                "equal",
                d,
                refs,
                (
                    "python verification/annuli/launch.py --check",
                    "python verification/annulus_spectrum/study.py",
                ),
                normal,
            )
    require(not spec, "unmatched spectrum")


def other_hierarchies():
    launches = V + "asymmetric/results.json"
    receipts = V + "asymmetric/receipts.json"
    for i, (d, r) in enumerate(
        zip(source(launches)["launches"], source(receipts), strict=True)
    ):
        require(
            r["inputs"][:5] == d["masses"] + d["winding_12_13_23"][:2]
            and sha(r["raw"].encode()) == r["sha256"],
            "half-turn reference",
        )
        yield hierarchical(
            "asym", d, {launches: i, receipts: i}, ("python verification/asymmetric/orbit.py",)
        )
    path = V + "hierarchy/sample/zero.json"
    for i, r in enumerate(source(path)):
        d = r["orbit"]
        require(r["receipt"].startswith(f"zero 1 {d['p']} {d['n']} "), "mass-eliminated return")
        yield hierarchical("cancel", d, {path: i}, ("python verification/hierarchy/cancel.py",))


def brake(family, label, receipt, word, refs, replay):
    launch = str(Path(receipt).with_name("launch.json"))
    if receipt == "analysis/returns/examples/parent/proof.json":
        launch = V + "arb_mass/examples/inputs/S2.json"
    proof = source(receipt)
    raw = pinned(ROOT / launch, PINS[launch])
    require(sha(raw) == proof["input_sha256"], "brake launch digest")
    require(
        proof["least_labelled_period"] is True
        and proof["status"] == "local_interval_inclusion",
        "unverified return",
    )
    a = proof["arithmetic"]
    x, y = [I(*a["root_box"][k]) for k in ("x", "y")]
    masses = tuple(I(*b) for b in a["mass_box"])
    require(all(m.lo == m.hi for m in masses), "need fixed mass")
    q = ((I(Q(-1, 2)), I(0)), (I(Q(1, 2)), I(0)), (x, y))
    centre = [
        sum(m * z[j] for m, z in zip(masses, q, strict=True)) / sum(masses) for j in (0, 1)
    ]
    binding = potential(q, masses)
    period = I(*a["T_star"])
    require((I(*a["full_period"]) * binding * binding.sqrt()).overlaps(period), "brake period")
    positions = tuple(
        tuple((z - c) * binding for z, c in zip(point, centre, strict=True)) for point in q
    )
    plane = {"simple_elliptic": "elliptic", "unstable": "unstable"}[
        a["spectrum"]["classification"]
    ]
    require(word == word[::-1], "brake retracing")
    return Orbit(
        f"{family}-{label}",
        family,
        masses,
        positions,
        ((I(0), I(0)),) * 3,
        period,
        (0, 0, 0),
        I(0),
        None,
        plane,
        None,
        word,
        1,
        {receipt: None, launch: None, **refs},
        replay,
    )


def brakes():
    old = "analysis/returns/inventory.csv"
    for i, r in enumerate(source(old)):
        row = brake(
            "s2",
            r["record"],
            "analysis/returns/" + r["receipt"],
            r["word"],
            {old: i},
            ("python analysis/returns/inventory.py",),
        )
        require(I(r["period_low"], r["period_high"]).overlaps(row.period), "period mismatch")
        yield row
    paired = "analysis/paired/results.json"
    for i, r in enumerate(source(paired)["cases"]):
        if r["arm"] != "axis":
            continue
        label = f"q{r['q']}"
        row = brake(
            "s2",
            label,
            f"analysis/paired/data/{label}-axis/proof.json",
            r["full_word"],
            {paired: i},
            ("python analysis/paired/examine.py",),
        )
        require((I(*r["period"]) / r["scale"]).overlaps(row.period), "paired period")
        yield row
    plan = "analysis/other_parent/plan.json"
    word = source(plan)["parent"]["word"]
    for name, receipt, factor in (("parent", "root.json", 1), ("q8", "post/proof.json", 8)):
        yield brake(
            "distinct",
            name,
            "analysis/other_parent/" + receipt,
            word * factor,
            {plan: None},
            (
                "python analysis/other_parent/ledger.py",
                "python analysis/other_parent/followup.py",
            ),
        )


def catalogue():
    rows = tuple([*equal(), *other_hierarchies(), *brakes()])
    for row in rows:
        verify_state(row)
    require(
        len(rows) == len({r.name for r in rows}) == sum(COUNTS.values()),
        "duplicate or missing identifier",
    )
    for family, n in COUNTS.items():
        require(sum(r.family == family for r in rows) == n, f"incomplete family: {family}")
    # Equal periods for different label permutations would require a separate
    # equivalence check. The present sample is separated by period or masses.
    for a, b in combinations(rows, 2):
        if a.period.overlaps(b.period):
            require(
                any(
                    not u.overlaps(v)
                    for u, v in zip(
                        sorted(a.masses, key=lambda m: m.lo),
                        sorted(b.masses, key=lambda m: m.lo),
                        strict=True,
                    )
                ),
                "distinctness unresolved",
            )
    return rows
