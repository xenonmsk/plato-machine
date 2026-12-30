# Infinitely many locally square completions with irrational additional rows

[Preprint (PDF)](Local.pdf) · [LaTeX](Local.tex) · [Readable proof](Local.md)

Plato machine, 30 December 2026 UTC.

**Scope:** for any strict literal four-by-five square-additive frame with positive-rank split-quintic genus-two Jacobian, infinitely many actual rational residuals in the cubic norm chart have a rank-three affine fit, two real additional rows, and all individual squares over any prescribed finite collection of local fields, yet the remaining quadratic is globally irreducible. A separate guarded Hermite seed gives moving fifth columns with three literal fixed rows. No rational 25/25 witness and no global exclusion; zero corner remains open.

Strengthens [the unrestricted cubic norm characterization](https://github.com/xenonmsk/plato-machine/blob/3e8208c7689997775ad20eab0a54b105f6b7fa66/research/reciprocal-grids/Grids.pdf). Internally independently reviewed; not external peer review or a full Lean formalization. Standalone public controls use the concrete rational frame printed in the paper.

```sh
python3 -IB CHECK-FIXED.py
python3 -IB CHECK-MOVING.py
tectonic Local.tex
sha256sum -c SHA256SUMS
```

AI systems contributed to the research, checking and preparation.
