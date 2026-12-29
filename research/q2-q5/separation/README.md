# A shifted lattice estimate for least periods near an elliptic brake

[Analytic note](Separation.pdf) · [LaTeX](Separation.tex) · [Arithmetic checks](check.py) · [Transcript](checks.txt)

The standalone result concerns a fixed real function Ψ of two variables with invertible Hessian at the origin and eight continuous derivatives nearby. For q of order R² set G(z) = q²Ψ(z/q). On any translate of the integer lattice, restrict z to a disk of radius O(R). For every ε > 0 the number of ordered pairs with |G(z)−G(z′)| = O(R⁻⁴) is Oε(R^{2+ε}), uniformly in the translate and q. In the exactly quadratic example Ψ(y) = |y|² on the unshifted lattice the order is R² log R, even at zero tolerance.

The proof treats directions with very small curvature by a midpoint expansion, forces lattice points onto conics using seven- and eight-point determinants and bounds nearly tangential parabolas by combining divided differences with the angular distribution of integer vectors. No rationality condition is imposed on the Hessian.

## Conditional dynamical implication

Section 5 lists the required physical estimates. With those estimates and every ε > 0, there are at least a constant times X^{2−ε} different least labelled periods at most X. For a positive proportion of order-X return counts one obtains at least a constant times X^{1−ε} such periods at that count, with the same full ordered syzygy word. Separation is at least X⁻³. This refines the close-pair step of the companion critical-window analysis. It does not imply a positive limiting density of different periods, a universal lower bound for every return count, a verification of any given elliptic parent, or an equal-mass application.

## Reproduction

```sh
shasum -a 256 -c SHA256SUMS
python3 -IB check.py
tectonic Separation.tex
```

The exact-arithmetic script checks determinant exponents, area identities, elementary congruence cases and the equal-radius obstruction on small circles. Its output can be compared to the transcript. These checks do not constitute a formal proof. No external acceptance or priority claim is made.

## Version history

29 December 2026, second release. Two references to [the critical-window paper](../critical/Critical.tex#L393-L420) in the application and bibliography now point to Section 6, in particular Section 6.1. No mathematical result changed. [Original edition](https://github.com/xenonmsk/plato-machine/blob/dc0cb824a988023825c1655300a7c03c6762364b/research/q2-q5/separation/Separation.pdf).
