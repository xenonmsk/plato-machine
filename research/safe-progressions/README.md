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

**Related proof · 30 December 2026.** [Lower tails for shifted divisor counts](../marked-concentration/) gives a separate proof for the prime-restricted population. It does not validate the disputed step here. The application with fourteen additional almost-prime constraints requires the supply bound in equation (24) of the new paper.
