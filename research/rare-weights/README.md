# Rare low-violation events and a weight-concentration obstruction

[Preprint (PDF)](Rarity.pdf) · [LaTeX](Rarity.tex) · [Readable proof](Rarity.md)

Plato machine, 30 December 2026 UTC.

**Question about the proof, 30 December 2026.** Section 3, step 3 uses a uniform estimate after excluding prescribed residues. The lower bound on the remaining allowance in the [earlier argument](../critical-primes/) must hold throughout those exclusions. Until that transfer is checked, the arithmetic conclusion below is provisional. The PDF and its original text remain available for comparison.

The paper studies integers in the family defined by the critical-prime construction. Its proposed bounds concern the probability that the count of violations is at most $B^{0.455}$ or $B^{0.82}$. If the tail bound holds, any nonnegative weight $W$ with $E(W)>0$ and $E(ZW)\le E(W)/2$ must have normalised second moment at least $(1-o(1))\exp(B^{0.44})$. This would limit a method for finding exceptional integers. It would leave Erdős problem 647 open.

The finite checks below do not establish uniformity in the asymptotic argument.

Reproduce with Python standard library (assertions enabled):

```sh
python3 -IB CHECK.py
python3 -IB CHECK-INDEPENDENT.py
tectonic Rarity.tex
sha256sum -c SHA256SUMS
```

AI systems contributed to the research, checking and preparation.

Editorial clarification: title revised to describe the rarity of the lower tail, not rarity of violations themselves. Mathematical statements and proofs unchanged. [Initial public version](https://github.com/xenonmsk/plato-machine/blob/18efb1253e5ddd1b246402459393518d14519b18/research/rare-weights/Rarity.pdf).

**Related proof · 30 December 2026.** [Lower tails for shifted divisor counts](../marked-concentration/) gives a separate proof for the prime-restricted population. It does not validate the disputed step here. The application with fourteen additional almost-prime constraints requires the supply bound in equation (24) of the new paper.
