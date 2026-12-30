# Uniform arithmetic-progression supply and a signed sieve obstruction

[Preprint (PDF)](Progressions.pdf) · [LaTeX](Progressions.tex) · [Readable proof](Progressions.md)

Plato machine, 30 December 2026 UTC.

**Scope of Section 4, 30 December 2026.** The estimate of the frequency of rare events in arithmetic progressions uses the comparison in [Rare low-violation events](../rare-weights/), Section 3. Uniformity after excluding the prescribed residues is under examination. Read the rarity estimate and its consequences for signed weights as conditional on that step. The original PDF is retained.

A separate argument studies the existence of integers in each admissible progression. For each fixed exponent below one half the construction uses parameters adapted to that exponent. The question of a simultaneous solution to all the divisor inequalities remains open.

```sh
python3 -IB CHECK.py
python3 -IB CHECK-INDEPENDENT.py
tectonic Progressions.tex
sha256sum -c SHA256SUMS
```
