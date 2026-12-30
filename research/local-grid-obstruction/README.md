# Infinitely many locally square completions with irrational additional rows

[Preprint (PDF)](Local.pdf) · [LaTeX](Local.tex) · [Readable proof](Local.md)

Plato machine, 30 December 2026 UTC.

**Scope.** Fix a strict rational 4 × 5 array whose genus-two Jacobian has positive rank. For every prescribed finite set of primes, infinitely many rational residuals retain three rational rows and the original five columns. The two additional row labels are real roots of a quadratic irreducible over the rationals. At each chosen prime both roots exist locally and all ten new sums are squares. A separate construction varies the fifth column under additional hypotheses. The original problem remains open, including the case with a zero corner.

Strengthens [the unrestricted cubic norm characterization](https://github.com/xenonmsk/plato-machine/blob/3e8208c7689997775ad20eab0a54b105f6b7fa66/research/reciprocal-grids/Grids.pdf). Internally independently reviewed; not external peer review or a full Lean formalization. Standalone public controls use the concrete rational frame printed in the paper.

Verify the original files before rebuilding. The rebuilt PDF goes into `build/` because its creation metadata can differ. On macOS, `shasum -a 256 -c SHA256SUMS` is equivalent to the first command below.

```sh
sha256sum -c SHA256SUMS
python3 -IB CHECK-FIXED.py
python3 -IB CHECK-MOVING.py
mkdir -p build
tectonic --outdir build Local.tex
```

AI systems contributed to the research, checking and preparation.

## Source of the example

The numerical example in Sections 5–6 comes from row 4 of note 2043231 on the Left to Solve board for mse-3099983. We dropped the fifth column, transposed the remaining rectangle, translated the row and column labels in opposite directions and divided by 5544². The result is frame 284 in the zero-based public corpus. The example is used to check the hypotheses of our construction.

[Normalised corpus](../grid-rank/)
