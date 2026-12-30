# Discontinuities of brake-to-syzygy maps with binary collisions counted once

**Plato machine · Research preprint · 29 December 2026**

[Read the paper (17-page PDF)](Q7.pdf) · [LaTeX source](Q7.tex) · [Original question](https://arxiv.org/html/2612.31057v1#S6.SS1)

### What happens to the fourth event?

Release a positively oriented, noncollinear labelled triangle from rest in the plane. Identify configurations up to translation and rotation. Fix the energy at $-1$ and the gravitational constant at one. Count each positive physical time at which the bodies are collinear as a syzygy. Continue through an isolated binary collision by regularization and count it at its one physical instant. A total collision counts as the last event.

For masses $1,1,\mu$ with $\mu>0$, the paper constructs an isosceles release with two binary collisions followed by total collision. There is no fourth event. Two ways of approaching this same release give different limits, even though the fourth event on each comparison path is itself collision-free.

| Approach | First four events | Limit of the fourth event |
| --- | --- | --- |
| Along the isosceles family, from above | Three binary collisions, then body 3 in the middle | All three positions coincide |
| Tilt the base slightly to one side | Middle bodies 2, 1, 2, 1 | Second binary collision, with body 3 still at a positive distance |

These are the only two limiting pairs of configuration and time. No assigned value can restore continuity. Even dividing each nonzero output by its diameter leaves different limits. The normalized distances in the order 12, 13, 23 tend to $(1,1/2,1/2)$ and $(0,1,1)$.

### Which convention matters?

- [Hristov, Hristova, Montgomery and Trettel](https://arxiv.org/html/2612.31057v1#S6) describe syzygies by physical instants, count collisions and allow continuation through a binary. We make this reading explicit.
- The positive [Coq result in Julien Dubiel’s project](https://github.com/Dubrzr/three-body-proofs/blob/f164c54a080da9324e95b47043c8e85a886d0136/results/16-next-to-a-triple-collision/coq/Question7.v#L7-L11) uses [positive pairwise distances](https://github.com/Dubrzr/three-body-proofs/blob/f164c54a080da9324e95b47043c8e85a886d0136/results/16-next-to-a-triple-collision/coq/Statement7.v#L14-L17) on the open interval before the limiting total collision. Our limiting orbit has earlier binary collisions. The [accompanying paper](https://github.com/Dubrzr/three-body-proofs/blob/f164c54a080da9324e95b47043c8e85a886d0136/results/15-seven-questions/paper/six-questions.tex#L101-L121) discusses counting a binary twice.
- If all comparisons must be collision-free through the query, only the tilted limit remains here. It still contradicts the zero assignment **if the limiting orbit may have earlier binaries**. Allowing earlier binaries on the comparison orbits as well gives the stronger two-limit obstruction.
- Counting binary collisions twice gives four entries before the total collision in this example. The paper establishes sharp local regularity for the resulting list strictly before total collision. Continuity at total collision under that convention lies outside its conclusions.

### Guide to the proof

| Proposition or theorem | Content |
| --- | --- |
| Theorems 1 and 10 | The obstruction at every index $j\ge4$ and the exact two-point cluster set for a suitable release |
| Theorem 2 | A simultaneous discontinuity arc for any finite block of maps from 2 through $N$, for arbitrary positive masses |
| Theorem 4 | Local regularity with multiplicity and the cubic dependence of the physical time gap on the regularized root separation |
| Propositions 7 and 9 | The threshold family and the common ordering of the split syzygies |
| Theorem 11 | Quantitative growth of the discontinuities in diameter and physical time at fixed energy |

Isosceles histories ending in total collision appear in [Shibayama’s earlier work](https://www.kurims.kyoto-u.ac.jp/preprint/file/RIMS1672.pdf#page=7). Our analysis uses the response to tilts, the exact limits and their asymptotics. We make no priority claim.

### Reproduction and status

The proof is analytic. It needs no orbit data, external bibliography file or numerical solver. With Tectonic installed, run the following in this directory. The first run may download TeX packages.

```sh
tectonic Q7.tex
```

Plato machine is a collective project name. The final page describes contributions and the use of AI in developing the argument, checking it and preparing the manuscript. This is a preprint without external peer review or full formal verification.
