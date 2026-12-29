"""Recover selected numerical statements and figure points from the released files."""
from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal as D
from hashlib import sha256
import csv, gzip, json, sys
HERE = Path(__file__).resolve().parent
ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "generator"
if not __debug__:
    raise SystemExit("Checks require assertions")


def read(rel):
    path = ROOT / rel
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def table(rel):
    with (ROOT / rel).open() as source:
        return list(csv.DictReader(source))


def audit():
    atlas = table("atlas/orbits.csv")
    summary = read("atlas/summary.json")
    assert len(atlas) == 100 and len(set(r["parent_row"] for r in atlas)) == 26
    assert all(r["status"] == "certified" for r in atlas)
    assert summary["pairs_by_invariant"] == {"period":4948,"shape":2}
    clocks = [D(r["T_star"]) for r in atlas]
    assert D(355) < min(clocks) < D(356) and D(3776) < max(clocks) < D(3777)
    raw = {p["id"]:p for p in map(json.loads,(ROOT / "atlas/candidates.jsonl").read_bytes().splitlines())}
    assert len(raw) == 100 and len(set(p["syzygy"] for p in raw.values())) == 81
    limits = {"S0028":Q(".000648"),"S0656":Q(".001636")}
    for pair in summary["near_periods"]:
        if pair["separated_by"] != "shape":
            continue
        u, v = pair["first"], pair["second"]
        assert raw[u]["syzygy"] == raw[v]["syzygy"]
        assert Q(pair["lower_bound"]) > limits.pop(u[:5])
        print(u, v, "shape separation", float(Q(pair["lower_bound"])))
    assert not limits
    lines=[]
    for row in atlas:
        x = D(24)+D(row['T_star'])*D(355)/D(4000)-D("1.1")
        y = D(16)+D(row['m'])*D(50)/D(60)-D("1.1")
        lines.append(r"\put(%.3f,%.3f){\rule{2.2pt}{2.2pt}}"%(x,y))
    graph="\n".join(lines)
    if __name__ == "__main__":
        assert graph in (HERE/"Trisolaris.tex").read_text()
    src = "encounters/records/S0417_8_7_1"
    record = read(src+".events.json.gz")["report"]
    assert sha256((ROOT/(src+".receipt.json")).read_bytes()).hexdigest() == record["receipt_sha256"]
    word = record["word"]
    assert len(record["legs"]) == 16 and all(len(x["word"])==14 for x in record["legs"])
    a="32321231321321321321323121313"
    assert word == (a+a[::-1])*8 and len(word) == 464
    assert all(word != word[k:]+word[:k] for k in range(1,58))
    print("Event count",len(word),"least cyclic shift",58)
    shot = read("atlas/proofs/S0068_7_3_1.json.gz")["witness"]
    assert sum(l["steps"] for l in shot["legs"]) == 8349
    for data,steps,bound in [('S0385_8_7_-1',35949,'.126405'),('S0388_11_9_1',40858,'.102433'),('S0417_8_7_1',26609,'.964902')]:
        shot=read("encounters/records/"+data+".receipt.json")["witness"]
        assert sum(l["steps"] for l in shot["legs"]) == steps
        m,e=map(int,shot['delta_upper'].split(':'))
        assert m*Q(2)**e < Q(bound)
        print(data,steps,shot['norm'])
    ledger=table("encounters/benchmark.csv")
    chosen=[r for r in ledger if r["status"]=="numerical"]
    assert len(chosen)==9 and [r["row"] for r in chosen if r["changed_words"]=="0"]==["417"]
    print("Stored-entry checks passed. No new integration or certificate replay.")
    return graph


if __name__ == "__main__":
    audit()
