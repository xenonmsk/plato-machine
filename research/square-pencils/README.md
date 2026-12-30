# Square-pencil compactification and denominator bounds for square-additive arrays

[Preprint (PDF)](Pencils.pdf) · [LaTeX](Pencils.tex) · [Readable proof](Pencils.md)

Plato machine, 30 December 2026 UTC.

**Scope.** The paper studies a sufficient polynomial-square construction (R2) for extending a strict rational four-by-four array to five rows and five columns. The projective candidate scheme has length four. After the original labels are scaled to integers by a common square, **a nonzero resultant** $C$ bounds the common denominator of the two new labels. In this case the denominator divides the largest square divisor of $|C|$. When $C=0$, Section 2 instead bounds the difference between the two denominator exponents at each prime.

For the Lagrange family, all six exceptional rational cores are excluded at unrestricted heights of the two added labels. A separate finite test excludes R2 completions throughout the primitive parameter box $|u|\le 20{,}000$, $1\le v\le 20{,}000$. It covers 486,361,583 primitive pairs, including the nonintegral projective residue chart at each odd prime. The unrestricted five-by-five problem remains open.

The paper was independently checked internally, including a complete replay of both modular algorithms and separate exact resultant and no-root certificates. It is not externally peer reviewed or fully formalized.

Reproduce with Python 3.10 or later, SymPy, NumPy and Node.js:

Verify the original files before rebuilding. The rebuilt PDF goes into `build/` because its creation metadata can differ. On macOS, `shasum -a 256 -c SHA256SUMS` is equivalent to the first command below.

```sh
sha256sum -c SHA256SUMS
python3 -IB ALGEBRA.py
python3 -IB CHECK-INDEPENDENT.py
node SIEVE-V8.js
python3 -IB SIEVE.py
mkdir -p build
tectonic --outdir build Pencils.tex
```

AI systems contributed to the research, checking and preparation.
