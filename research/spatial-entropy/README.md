# Reproduction supplement: Positive entropy in the spatial isosceles three-body problem

The paper and Technical-proof.md describe the theorem, physical clock and rigorous Krawczyk/graph proof. The interval producer and independent exact consumer constitute a complete reproducible certificate for the stated closed parameter interval. Four supplemental mathematical notes provide the construction, graph, boundary-value system and deterministic exact inverse.

## Exact receipt checks (Python 3)

From the extracted directory:
```sh
sha256sum -c SHA256SUMS
python3 R-X-CHECK.py . .
python3 C3-CHECK-FINAL.py
for k in $(seq 0 15); do python3 BVP-FINAL-CHECK.py check "$k" 16 1/80; done
``` 
These consume stored certified interval results and recheck all exact inequalities. The proof of the enclosures depends on the interval producer; to reconstruct them from scratch:

## Full physical replay

Use x86-64 Linux and GCC, with the IEEE guards enforced by the programs. The script compiles using C++17, rounding-math, no FP contraction and no fast math. No external numerical packages are required.
```sh
mkdir fresh
cp *.cpp *.py CHAIN-FINAL.json edges-final-input.txt X-FULL-REPLAY.sh fresh/
(cd fresh && WORKERS=3 sh X-FULL-REPLAY.sh)
python3 R-X-CHECK.py fresh .
```
For a full independent replay the latter checks the fresh actual interval output against the stored root receipts and the two exact archives, as well as all exact rational mathematical inequalities. The paper does not claim positivity outside its stated closed interval or an inertial-periodic result for planar equal masses.
