"""Check identities and a near-period pair from stored bounds. No integrations."""

import gzip
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "verification/arb_chain"))
from chain import ctx, ensure, identify  # noqa: E402
from evidence import exact, inspect, separate  # noqa: E402
from prove import fingerprint, parse  # noqa: E402


def load(p):
    return parse(gzip.decompress(p.read_bytes()) if p.suffix == ".gz" else p.read_bytes())


def records(name, source):
    raw = source[name]
    receipt = load(HERE.parent / "proofs" / (name + ".json.gz"))
    ensure(receipt["input_sha256"] == fingerprint(raw), "Input link")
    return receipt["witness"], parse(raw)


def tighter(a, b):
    ensure(a["center"] == b["center"] and a["energy"] == b["energy"], "Different chart")
    ensure(
        0 < exact(b["post_radius"]) < Fraction(1, 1 << a["radius_exponent"]),
        "No strict inclusion",
    )
    for x, y in [
        (a["T_star"], b["T_star"]),
        (a["stability"]["trace"], b["stability"]["trace"]),
        (a["stability"]["trace_square"], b["stability"]["trace_square"]),
    ]:
        ensure(
            max(exact(x[0]), exact(y[0])) <= min(exact(x[1]), exact(y[1])), "Disjoint outputs"
        )


def run():
    ctx.prec = 432
    for name, tag in (("9_5_1", "pure-arb"), ("77_43_1", "scaled"), ("274_153_1", "scaled")):
        record = load(HERE / f"{name}.{tag}.json")
        original = ROOT / "data/solutions" / (name + ".json.gz")
        witness = record["witness"]
        ensure(record["input_sha256"] == fingerprint(original.read_bytes()), "Changed source")
        ensure(record["link"] == identify(witness, load(original)), "Wrong containment")
        ensure(
            record["link"]["strict"] and witness["stability"]["result"] == "linearly_unstable",
            "Scope",
        )
    source = {
        parse(line)["id"]: line
        for line in (HERE.parent / "candidates.jsonl").read_bytes().splitlines()
    }
    ctx.prec = 352
    key = "S0068_7_3_1"
    a, r = records(key, source)
    b = load(HERE / (key + ".arb-lagrange.json"))
    ensure(
        fingerprint(source[key]) == b["input_sha256"] and b["backend"] == "arb-lagrange",
        "Alternate integration",
    )
    tighter(a, b["witness"])
    ensure(inspect(b["witness"], r) == b["link"], "Alternate input binding")
    pair = [records("S0028_41_30_" + s, source) for s in ("-1", "1")]
    x, y = [inspect(w, r) for w, r in pair]
    method, shape = separate(x, y)
    bounds = [exact(t) for q in (x, y) for t in q["T_star"]]
    diff = max(bounds) - min(bounds)
    ensure(pair[0][1]["syzygy"] == pair[1][1]["syzygy"], "Different sampled labels")
    ensure(
        method == "shape" and shape > Fraction(648, 10**6) and diff < Fraction(4, 10**37),
        "Pair test",
    )
    print("Stored A01 inclusions and the alternate S0068 flow agree.")
    print("Sampled word length", len(pair[0][1]["syzygy"]))
    print("Upper bound for absolute period difference", float(diff))
    print("Lower bound for unordered shape gap", float(shape))
    print("No exact equality of periods is claimed. No flow integration was performed.")


if __name__ == "__main__":
    run()
