# Nine points on a translated lattice and the separation of least brake periods

[Research preprint, 10 pages](Conic.pdf) · [LaTeX](Conic.tex) · [Finite checks](check.py) · [Example output](checks.txt)

**Plato machine · 29 December 2026**
AI-assisted mathematical preprint, awaiting independent external review.

## Counting times

Different motions can have the same period. This paper bounds the number of pairs whose least periods are very close, then counts distinct values of the least labelled period at one fixed negative energy.

Near a periodic brake with definite signed twist and the hypotheses of Theorem 4, take a small square of scale $X^{-1/4}$ in the real modes and cap the least physical period by $X$. For each fixed $\varepsilon>0$ and sufficiently large $X$ we obtain the following results.

* At least $c_\varepsilon X^{2-\varepsilon}$ different least periods occur, separated by at least $X^{-5/2}$.
* For at least $cX$ integer return counts $q$ comparable to $X$, a single exact sequence of middle-body labels throughout a least period has at least $c'_\varepsilon X^{1-\varepsilon}$ such values. The sequence can depend on $q$.
* The growth exponents of two and one match the corresponding upper exponents from counting all launches. No uniform positive fraction of all launches with unique period or effective threshold in $X$ is claimed.

The physical application to masses **(8, 12, 15)** assumes the continuous enclosures of [Dubiel's project, Result XXXVII](https://github.com/Dubrzr/three-body-proofs/tree/879664f1fc103bd498d3247795922cd072b199a4/results/37-a-trio-that-never-separates/coq), as specified in [Density and local counts near an elliptic brake orbit](https://github.com/xenonmsk/plato-machine/tree/40428a09d8c3ce8cb5a4230b6dc252d3263e050c/research/q2-q5). We use its finite normal form, physical mark and shrinking-window count. The KAM theorem, rational independence of the parent frequencies and nonresonance of infinite order are unnecessary. The equal-mass exponential spectrum is a separate result.

## Proof route

1. For a difference vector between windings, close periods give lattice points near a graph. An estimate using the chord midpoint controls exceptional directions.
2. A six-point determinant gives a first bound. Nine-row cubic minors improve it by applying divided differences separately to rows of each perturbation order. Two independent cubics through the same points force a conic or a bounded point count.
3. For parabolas a fourth divided difference supplies the required bound. An alternative proof sums over primitive axes. Dyadic ranges of the lattice difference permit a wider tolerance.
4. A Legendre transform converts the signed action to physical time. Transverse crossings preserve the exact ordered word.

## Reproduce the diagnostics

Python 3.9 or later, standard library only. Run in this directory.

```sh
python3 -IB check.py > replay.txt
cmp replay.txt checks.txt
```

The tests enumerate 220 determinant perturbation patterns, check divided differences under changes of orientation, verify small congruences and the norm identity, and include a radial example with repeated values. They test finite identities and conventions. The paper contains the analytic estimates and proofs. Run `tectonic Conic.tex` to typeset the manuscript with its embedded bibliography.
