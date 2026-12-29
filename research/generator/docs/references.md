# Sources and attribution

## Origin of the seeds

I. Hristov, R. Hristova, T. Puzynina, Z. Sharipov and Z. Tukhliev, [Numerical search for three-body periodic free-fall orbits with central symmetry](https://arxiv.org/abs/2503.00432), DOI [10.1016/j.cnsns.2025.109066](https://doi.org/10.1016/j.cnsns.2025.109066). The starting velocities and the quarter-period construction are prior work. The public [Sofia Euler table](https://db2.fmi.uni-sofia.bg/3bodysym4860/) is indexed from one. The built-in predictor begins at its first row. The multi-parent atlas uses 26 other rows, identified in [inputs.csv](../atlas/inputs.csv). The close-pass examples begin at rows 385, 388 and 417. The choice of a row labels the origin of a numerical search. No continuous branch from that parent is asserted.

The triangle example uses a perturbation of row 17 of the [2024 Sofia table](https://db2.fmi.uni-sofia.bg/3bodyfree/). See I. Hristov, R. Hristova, V. Dmitrašinović and K. Tanikawa, [Three-body periodic collisionless equal-mass free-fall orbits revisited](https://arxiv.org/abs/2308.16159). Numerical tests use selected example parameters for validation. The original tables remain with their authors.

## Verification

* F. Johansson, [Arb: Efficient Arbitrary-Precision Midpoint-Radius Interval Arithmetic](https://arxiv.org/abs/1611.02831).
* [FLINT real balls](https://flintlib.org/doc/arb/index.html) and [python-flint](https://python-flint.readthedocs.io/).
* The [shooting reduction](validation.md), [local clock calculation](../encounters/DESIGN.md) and [interval bounds](../verification/arb_chain/bounds.md) specify the methods behind these particular records.

A proof of local existence concerns a solution in an explicit neighbourhood. The label, proposed phase and symbolic diagnostics do not establish newness, uniqueness outside the isolating box or a particular topological classification. Comparisons are confined to the finite sets described in this release.

## AI assistance

The Plato machine project used AI assistance in developing the mathematics, writing software, running numerical experiments and checking this release. Earlier archival records preserve their original credit fields. These fields document historical attribution. They are not an independent measurement of the models or compute budgets used. The numerical programs require no model service.

## Citation

Please cite Konstantin Maltsev, *Trisolaris: planar three-body brake orbits and interval verification*, Plato machine, 2026, with the exact release or commit used. Credit Hristov and collaborators separately for the source orbits. Original code is under [MIT](../LICENSE). The [data licence](../data/LICENSE.md) describes the supplied records.
