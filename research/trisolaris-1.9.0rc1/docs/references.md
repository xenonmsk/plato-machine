# Sources and citation

## Citing this version

**Software**

Konstantin Maltsev (2026). *Trisolaris: planar three-body orbits, inverse design and interval verification*. Release candidate 1.9.0rc1. Plato machine. Specify the Git commit used. [Source repository](https://github.com/xenonmsk/trisolaris).

**Catalogue**

Konstantin Maltsev (2026). *Trisolaris: 100 equal-mass three-body brake orbits*. Version 1.0.0. Plato machine. [Data in the source repository](../data). Please identify the version and any modifications when redistributing records.

**Orbit atlas**

Konstantin Maltsev (2026). *Trisolaris orbit atlas: equal-mass continuations from multiple Euler starts*. Development version 1.6.0.dev0. Plato machine. [Data and reproduction](../atlas/README.md). Credit Hristov et al. (2025) separately for the parent starts. The interval software uses [FLINT](https://flintlib.org/doc/arb/index.html) and [python-flint](https://python-flint.readthedocs.io/en/latest/). The mathematical background for real balls is [F. Johansson, Arb: Efficient Arbitrary-Precision Midpoint-Radius Interval Arithmetic](https://arxiv.org/abs/1611.02831).

The [machine-readable citation](../CITATION.cff) distinguishes code and data.

Original data and verification receipts retain the attribution recorded when they were produced. Replay accepts the exact historical capitalization of the project name. The authorship, licences, numerical bounds and input digests are unchanged.

## AI assistance

**Astra 6.2 / Astra 6.3 / Sol 6.2**

AI tools assisted with mathematical exploration, software development, analysis of results and preparation of the documentation. The generator and verification tools run locally without an AI service. The reported digits in the A01 catalogue and the current orbit atlas come from interval enclosures. The sampled words and drawings are numerical. Numerical search results and exported trajectories have separate accuracy limits. AI-assisted review does not constitute independent peer review.

## Origin of the seed

I. Hristov, R. Hristova, T. Puzynina, Z. Sharipov and Z. Tukhliev (2025). [Numerical search for three-body periodic free-fall orbits with central symmetry](https://arxiv.org/abs/2503.00432). *Communications in Nonlinear Science and Numerical Simulation* **151**, 109066. DOI `10.1016/j.cnsns.2025.109066`.

The atlas derives its input seeds from the same Euler table. The [atlas parent records](../atlas/parents/README.md) identify the exact rows used. The [rest-triangle examples](rest.md) use perturbations near row 17 of the 2024 free-fall table and row 1 of the 2025 free-fall table.

The built-in generator uses the velocities from row 1 of the [Sofia Euler table](https://db2.fmi.uni-sofia.bg/3bodysym4860/) in binary64. The [two-seed example](../examples/seeds.jsonl) uses the velocities and full periods of Euler rows 1 and 68 from the same source. The [close-encounter example](../examples/encounters/README.md) uses row 60 directly. Its other parent was recovered by a separate velocity search and matched to row 28 afterwards. The [smaller-box example](../examples/narrow/README.md) starts from Euler row 131. The numerical diagnostic example uses the first free-fall entry. The free-fall coordinates in the catalogue follow [equation (4), page 4](https://arxiv.org/pdf/2503.00432#page=4). The seed and the quarter-period construction are prior work. The built-in predictor has fixed cubic coefficients. User-supplied seeds have their own numerically estimated coefficients.

## Comparison data

- I. Hristov, R. Hristova, V. Dmitrašinović and K. Tanikawa (2024). [Three-body periodic collisionless equal-mass free-fall orbits revisited](https://arxiv.org/abs/2308.16159). *Celestial Mechanics and Dynamical Astronomy* **136**, 7. DOI `10.1007/s10569-023-10177-w`. The [Sofia tables](https://db2.fmi.uni-sofia.bg/3bodyfree/) list 24,582 starts.
- The 2025 Sofia free-fall table adds 4,860 comparison entries. Some also occur in the earlier data.
- X. Li and S. Liao (2019). [Collisionless periodic orbits in the free-fall three-body problem](https://arxiv.org/abs/1805.07980). *New Astronomy* **70**, 22–26. DOI `10.1016/j.newast.2019.01.003`. Only the 30 printed equal-mass starts enter the comparison.

The comparison covers 29,472 tabulated starts. The input catalogues remain available from their respective authors. They are not redistributed here.

## Further reading

[Surveying three-body brake orbits](https://arxiv.org/abs/2612.31057) discusses syzygies, symmetries and counting. [Interval certification of selected equal-mass three-body periodic brake orbits](https://github.com/tkmt-lab/three-body-brake-orbit-certificates) is a separate certification project on selected initial conditions.

## Positive masses and syzygy maps

Guéorgui Maissouradze, [stable free-fall examples, version 3](https://zenodo.org/records/24693035). The [adaptation notes](../verification/arb_mass/examples/README.md#source-adaptation-and-credit) give the exact records and the conversion from half-periods.

R. Moeckel, R. Montgomery and A. Venturelli, [From Brake to Syzygy](https://arxiv.org/abs/1109.1089), Theorem 1. The [bracketing argument](../verification/syzygies/README.md#an-exceptional-start-between-two-regular-cells) uses continuity away from the equilateral puncture.

## Stability and side ordering

- [Hristov, Hristova and Tanikawa](https://arxiv.org/abs/2510.22802) and the [eight Sofia tables](https://db2.fmi.uni-sofia.bg/3bodystab971/) supply Euler starts and published numerical comparisons. The [audit](../analysis/sofia/README.md) documents the selection and checksums.
- [Link et al.](https://arxiv.org/html/2611.41774v1), Theorem 1.2 and §5, motivate the [unequal-mass test](first-syzygy.md).
- [Kapela and Simó](https://arxiv.org/abs/1105.3235) study rigorous KAM tests for symplectic return maps. [Chen, Chen, Liang and Yuille](https://arxiv.org/abs/2612.37210) treat spatial periodic solutions. Their 75 linear instabilities came from 185 selected spatial candidates. This fraction is not an estimate for the planar Sofia data.

[The first crossing](first-syzygy.md) and [the brake-plane deduction](brake-tori.md) are working arguments. The external KAM theorem, its hypotheses and the source of the S2 data are given explicitly there. The [scope of the Lean results](../verification/lean/README.md) is narrower.

## Companion manuscript

Citation pending. The finite-orbit validation uses the equations of motion and the supplied enclosures directly. It requires no result from the companion manuscript.
