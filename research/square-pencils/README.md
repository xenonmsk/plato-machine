# Square-pencil compactification and denominator bounds for square-additive arrays

[Preprint (PDF)](Pencils.pdf) · [LaTeX](Pencils.tex) · [Readable proof](Pencils.md)

Plato machine, 30 December 2026 UTC.

**Scope:** a sufficient square-polynomial route (R2) toward the five-by-five square-sum problem, starting from an arbitrary strict four-by-four square-additive core. The projective candidate scheme has length four; a homogeneous resultant bounds denominators of every actual R2 completion. All six genuine exceptional cores in the Lagrange family are excluded for unrestricted appended labels. The entire primitive parameter box |u| ≤ 20,000, 1 ≤ v ≤ 20,000 (486,361,583 primitive pairs) is excluded within this chart, including the nonintegral projective residue chart. This is not a necessary characterization of unrestricted 5×5 solutions; no such proof is claimed.

The paper was independently checked internally, including a complete replay of both modular algorithms and separate exact resultant and no-root certificates. It is not externally peer reviewed or fully formalized.

Reproduce with Python 3.10 or later, SymPy, NumPy and Node.js:

```sh
python3 -IB ALGEBRA.py
python3 -IB CHECK-INDEPENDENT.py
node SIEVE-V8.js
python3 -IB SIEVE.py
tectonic Pencils.tex
sha256sum -c SHA256SUMS
```

AI systems contributed to the research, checking and preparation.
