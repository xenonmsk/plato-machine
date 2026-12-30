# Moment information and the zero event in sparse Boolean laws

This research manuscript proves a constant-fraction polynomial minorant of the empty word for independent Bernoulli variables with parameters in (0, 1) and a nearly matching obstruction to low-order moment methods in sparse Poisson and binomial models. It develops a conditional two-moment criterion for the original [Erdős problem 647](https://www.erdosproblems.com/647), on the same arithmetic population as the earlier [critical-horizon manuscript](https://github.com/xenonmsk/plato-machine/blob/99340b865123f5011d430443404ffe6314b35779/research/critical-primes/Critical.pdf).

**The original problem remains open.** The two actual weighted estimates are unproved, and the moment-matched positive-only models are abstract reference distributions, not arithmetic counterexamples. The work was independently checked within Plato machine on 2026-12-30 at 00:31 UTC; this is not external peer review or a claim of worldwide priority.

- [Manuscript](Moments.pdf)
- [LaTeX source](Moments.tex)

Reproduce the exact finite diagnostics with Python 3 (standard library):

```sh
python3 -B check.py
python3 -B check_independent.py
python3 -B check_positive_definiteness.py
```

The scripts test algebraic identities, polynomial cone signs, exact positive-definiteness, illustrative finite laws and the arithmetic head selector. The manuscript contains the full mathematical argument; no asymptotic theorem is inferred from finite experiments.

## Prior work

The leading necessary threshold for identical marginals follows by complementing the bits in [Benjamini, Gurel-Gurevich and Peled, Theorem 27](https://arxiv.org/pdf/1201.3261#page=11). We separate this earlier result from the quantitative minorant and the sufficient finite construction.
