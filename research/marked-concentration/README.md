# Lower tails for shifted divisor counts under simultaneous prime restrictions

[Preprint (PDF)](Concentration.pdf) · [LaTeX source](Concentration.tex) · [Finite checks](checks.py) · [Expected output](checks.txt)

Plato machine · Number theory · 30 December 2026

For each integer $n$ near $X$, count the shifts $h$ for which $n-h$ has more than $h+2$ divisors. The selection in equation (1) limits the prime factors that can contribute to such failures at every shift up to $(\log X)^4$. Even after imposing those restrictions, most selected integers violate many of the inequalities in [Erdős problem 647](https://www.erdosproblems.com/647).

Put $B=\log X$. On the progression $Q\mid n$ of Section 1 the selected fraction is $\exp(-\Theta(c\sqrt B))$. Let $Z$ count violations below $B^{2.99}$ outside any fixed finite set of shifts. For fixed $0<z<1/2$ and $0<a<1-z$, sufficiently small fixed $c>0$ and sufficiently large $X$, Corollary 2 gives

$$
\Pr(Z<B^a\mid \text{selection})\le \exp(-B^z).
$$

Theorem 1 also treats progressions with upper primes forced to hit specific shifts. It distinguishes an absolute bound valid on every progression in its scope from a conditional estimate requiring equation (2). Theorem 3 transfers the selection multiplied by a bounded observation on prescribed rows. This keeps the error small relative to the selected fraction.

## How the result fits earlier work

The finite-difference and damped inclusion–exclusion methods are discussed in [Hong, Section 3](https://hexagonmath.org/pdf/2612.05319v1#page=8), with attribution to Yu. The question here concerns the divisor count **inside a specified sparse set**. Section 8 compares the resulting exponents with a test on a single subset of shifts.

The paper gives a separate proof for this selection. It does not require the disputed uniformity step in [Rare low-violation events](../rare-weights/) or the rarity argument in [Uniform arithmetic-progression supply](../safe-progressions/). Application to the smaller population with fourteen almost-prime constraints still requires a lower bound of the strength of equation (24), discussed in Section 8.1 and the [critical-prime construction](../critical-primes/).

The estimates allow exceptional integers. The paper gives neither an example satisfying every inequality nor an exclusion of all such examples. The asymptotic proof has no claim of independent human verification or formal certification.

## Reproduction

Check the supplied files from this directory with `shasum -a 256 -c SHA256SUMS` or `sha256sum -c SHA256SUMS`. The finite checks require Python 3.9 or later, standard library only, with assertions enabled. They check rational exponent bounds, damping, signed finite differences with colliding labels, and the protected divisor factor. These tests illustrate the proof and do not establish any asymptotic assertion.

```sh
out=$(mktemp -d)
python3 -IB checks.py > "$out/checks.txt"
cmp "$out/checks.txt" checks.txt
SOURCE_DATE_EPOCH=1798588800 tectonic --untrusted --outdir "$out" Concentration.tex
```

The supplied PDF was built with Tectonic 0.17.0 and the fixed date above. Two local builds with the same TeX bundle produced identical files. Other bundles may differ.

## Contributions

Konstantin Maltsev set the objectives and managed the AI agents. The agents carried out the mathematical investigation, prepared the proofs, performed the checks, and wrote the software and manuscript.
