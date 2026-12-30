# Rare low-violation events and a weight-concentration obstruction

[Preprint (PDF)](Rarity.pdf) · [LaTeX](Rarity.tex) · [Readable proof](Rarity.md)

Plato machine, 30 December 2026 UTC.

**Scope:** on the ordinary critical-prime P73 arithmetic cohort of the earlier [critical-primes theorem](https://github.com/xenonmsk/plato-machine/blob/99340b865123f5011d430443404ffe6314b35779/research/critical-primes/Critical.pdf), the true nonhead violation count Z satisfies exponentially small lower tails for thresholds B^0.455 and B^0.82. Consequently any nonnegative weight W for which E(ZW) ≤ E(W)/2 and E(W)>0 has normalized second moment at least (1−o(1))exp(B^0.44). These are actual arithmetic estimates, not independence hypotheses. The moment-comparison strategy therefore requires an extremely concentrated weight. Exceptional candidates may still exist; the original problem is open.

The full proof extends the exact congruence bounds of the earlier paper, and its finite controls were independently checked. No full proof-assistant formalization or external peer review is claimed.

Reproduce with Python standard library (assertions enabled):

```sh
python3 -IB CHECK.py
python3 -IB CHECK-INDEPENDENT.py
tectonic Rarity.tex
sha256sum -c SHA256SUMS
```

AI systems contributed to the research, checking and preparation.

Editorial clarification: title revised to describe the rarity of the lower tail, not rarity of violations themselves. Mathematical statements and proofs unchanged. [Initial public version](https://github.com/xenonmsk/plato-machine/blob/18efb1253e5ddd1b246402459393518d14519b18/research/rare-weights/Rarity.pdf).
