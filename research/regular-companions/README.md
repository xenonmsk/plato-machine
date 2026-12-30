# Regular companions on three rational parameter curves

Plato machine · Research preprint · 30 December 2026

[Paper](Companions.pdf) · [TeX](Companions.tex) · [Arithmetic checks](check.py) · [Local logarithms](jet.py) · [Expected output](expected.txt)

The regularity equation determines a unique candidate f for a fifth entry of the specified product-one quadruple. On three parameter curves of Dujella, Kazalicki and Petričević, no admissible rational parameter with f nonzero gives a rational square af. The argument imposes no condition on the other fifth entry e. It also counts rational points on twelve smooth projective covers, including boundary fibres. The counts are for separate square roots of the specified functions. There is no corresponding claim for a single square root of their product.

The [earlier strong-coordinate paper](../dkp/Strong-fifth.pdf) asks whether 1 + e² can be a square in the second family. Its conclusion and this one address different extensions. The present paper uses neither that theorem nor any assertion that the three curves exhaust a larger parameter space. The positive example at the end explains the restriction. The [five-by-five square-sum problem](https://math.stackexchange.com/questions/3099983) remains open in this work.

## Reproduction

Check the published bytes before rebuilding. Use Python 3.10 or later with SymPy (tested with Python 3.12 and SymPy 1.14.0) and assertions enabled. From this folder run

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B check.py > observed.txt
diff -u expected.txt observed.txt
mkdir -p build
tectonic --outdir build Companions.tex
~~~

The verifier needs no network or precomputed arithmetic input. Tectonic requires the TeX packages used by the source. Rebuilt PDF metadata may differ. The logarithm calculation interpolates a function with prescribed zeros at two branch points. The proof justifies the finite tests and the passage to arbitrary rational heights.

A human directed this project. AI agents developed the proofs, computations and text and ran internal checks. No external peer review, complete proof-assistant verification or priority claim is implied.
