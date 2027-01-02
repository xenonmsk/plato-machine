# Reproduction supplement: The longest wait for a syzygy

The exact statements and proofs are in the accompanying manuscript, a0/A0-proof.md, a1/Mass-transition-proof.md, and isosceles/Invariant-optimum-proof.md.

## Quick independent exact checks (Python 3)

From the extracted directory:
```sh
sha256sum -c SHA256SUMS
(cd a0 && python A0-CANONICAL.py && python A0-INDEPENDENT.py)
(cd a1 && python a1-exact-independent.py && python a1-m2-limit.py && python R-A1-INDEPENDENT.py)
(cd isosceles && python small-x-proof.py && python check-cover.py light && python check-cover.py total && python check-cover-mixed.py mixed && tar xzf iso-receipts.tar.gz && python iso-consumer.py mixed-light-euler-comparison.log)
```

These check rational brackets and exhaustive closed partitions. Stored interval producer receipts are not themselves a substitute for recomputing the enclosure.

## Full interval producer replay

On x86-64 Linux, GCC with IEEE binary arithmetic, round-to-nearest and FTZ/DAZ off (the programs enforce guards):
```sh
cd isosceles
for f in light-binary-comparison total-heavy-middle-comparison mixed-light-euler-comparison; do
  g++ -O3 -std=c++20 -frounding-math -ffp-contract=off -fno-fast-math "$f.cpp" -o "$f"
  ./"$f" > "$f.fresh.log"
  cmp "$f.fresh.log" "$f.log"
done
tar xzf iso-receipts.tar.gz
g++ -O3 -std=c++20 -frounding-math -ffp-contract=off -fno-fast-math iso-beta-fast.cpp -o iso-beta-fast
for i in 0 1 2 3 4 5 6 7; do
  ./iso-beta-fast 256 < "iso-input$i.txt" > "iso-fresh$i.txt"
  cmp "iso-fresh$i.txt" "iso-log$i.txt"
done
python iso-consumer.py mixed-light-euler-comparison.log
```
The eight partial source boxes form one exact closed rectangle; replay was independently reproduced for every one. The optional SciPy Cartesian A0 diagnostic is not part of the proof. Its floating-point numbers are not exact enclosures.

The conclusions are sharp only in the invariant isosceles class at M=2; the general two-sided longest-wait maximum remains open.
