# Periodic triples in thin virial annuli

A near-circular binary and a distant third body can complete very different numbers of revolutions before their labelled state repeats. This directory generates such motions from **integers alone** for three unit masses, G = 1 and energy −1. No orbit catalogue or previous solution is needed. These solutions carry angular momentum and have no simultaneous stop.

Richard Montgomery's [Halfway between Heaven and Hell, §1.2, Question 3](https://arxiv.org/html/2603.18434v1#S1.SS2) asks how bounded motions change with the thickness of a virial annulus. Here the thickness k is the maximum of |2/U − 1| at energy −1, where U is the positive Newtonian potential. We count distinct triples of pair windings in the inertial plane. One motion suffices for each lower bound. Classifying all motions with those windings remains open in this analysis.

## Results and evidence

| Scope | What can be checked |
|---|---|
| [Parameter proof](uniform.md) | For every coprime p > 0 and 0 < \|n\| ≤ p/256, a collision-free solution with windings (p,n,n), least labelled period 0.96 < 2T/(πp) < 1.11 and k < 6(n/p)². A single interval calculation covers the parameter domain. The symmetry, radial bound and counting arguments are given in writing. |
| [Two caps](uniform.md#applying-two-caps) | At period ≤ 10,000 there are at least 78,052 winding types up to relabelling at thickness ≤ 3/32768, including at least 7,410 at thickness ≤ 0.000001. The first bound becomes 234,156 if the close pair is labelled in all three ways. |
| [30 individual solutions](sample/orbits.csv) | 15 pairs of opposite outer rotation. Signed windings, extrema over the full orbit, normalized periods, potential oscillation and collision clearance. Eight solutions were repeated on a finer mesh with strict inclusion in a common uniqueness box. Twenty-two are inside the uniform domain. |
| [Physical initial data](sample/launches.json) | Outward decimal intervals for each position and velocity in body order. The starting triangle is collinear. Only the unknown root inside its shooting box has the asserted periodicity. Rounding the coordinates to a point loses that guarantee. |
| [Test of signed differences](sample/splitting.json) | All eight [prespecified comparisons](predictions.md) passed. The counter-rotating member was thinner and had a longer period. Both inequalities refer to complete physical periods after separate energy normalization. |
| [Analytic calculation](branch.md) | A proposed derivation of signed corrections to k and T on the local branch. The leading 7/12 target came from the parallel mathematical study of the same project. The quarter construction was developed separately. The limiting claim needs a mathematical reading independently of the finite tests. |

The exploratory set includes both signs for p = 65,536 because one sign had been tried before freezing the test. The parameter proof and counting bounds were developed after the finite comparisons. None of these results certifies nonlinear stability, optimal thickness, novelty relative to all published catalogues or a formal proof of the physical flow.

## Reproduction

From the repository root, use Python 3.10 or later. The stored interval checks here use the standard library. Rebuilding the workers requires C++17, FLINT 3 with Arb, MPFR and GMP. The build uses FLINT_PREFIX or pkg-config when available.

```sh
python verification/annuli/slab.py --cap 10000 --thickness 0.000001
python verification/annuli/audit.py
python verification/annuli/launch.py --check
python verification/annuli/tests.py
bash analysis/paired/check.sh --family
```

The last command builds both workers, recomputes the parameter proof and all 38 point integrations and checks root identity. To generate a new motion and its receipt, or to repeat the count with freshly computed parameter bounds, use

```sh
python verification/annuli/launch.py --pair 3125 -4 > motion.json
python verification/annuli/slab.py --integrate --cap 5000 --thickness 1/50000
```

The individual solver accepts coprime p and n with 8 ≤ p ≤ 100,000 and 0 < 8\|n\| ≤ p. It can fail to enclose an individual root even inside the existence domain. Outside that domain a successful inclusion applies to the selected box alone. The time-cap utility supports positive integer caps up to 100,000. This software limit plays no role in the proof.

The [Cartesian comparison](sample/cartesian.json) uses a separate numerical implementation in twelve coordinates. It checks 30 quarters and four full periods for p = 16 and 32. The largest endpoint projection residual of the quarters was below 1.84 × 10⁻⁴⁷. This checks physical scaling and the projection convention. It has no rigorous error bound.

```sh
bash verification/build.sh --cartesian-only
python verification/annuli/cartesian.py --full
```

## What is trusted

[Quarter shooting](quarter.cpp) works in the [Jacobi coordinates](design.md). Floating-point corrections only supply a centre. The verifier augments the state by its derivatives with respect to three shooting parameters. A closed Picard tube bounds that augmented state at every intermediate time. A degree-21 Taylor polynomial is followed by the order-22 coefficient evaluated on the tube, with the full step length included. For the inverse cube of distance, the series for squared distance D and weight W satisfy 2DW′ + 3D′W = 0. This recurrence is evaluated with Arb balls and dual variables.

At fixed endpoint angle the fourth derivative column is the vector field projected onto the four constraints. A point preconditioner C is accepted only when the infinity norm of I − CJ plus the preconditioned residual norm divided by the common box radius is strictly below one. Positivity, winding lifts and ordering are checked on every closed tube. To certify the global extrema, the worker proves one sign of U′ on interior steps and the corresponding opposite curvatures on the two end steps. The exact root has U′ = 0 at both ends by reflection. The Taylor remainder for the derivative tests includes the factor 22 or 22 × 21.

[The arithmetic audit](audit.py) reads dyadic balls as exact fractions, recomputes the contraction, physical normalization, endpoint bounds and containment tests, and matches the tables. The launch exporter also checks centre of mass, momentum and energy. With stored input the audit assumes the flow, derivative, guard and extremum enclosures. Fresh mode relies on the C++ implementation, the FLINT arithmetic and the compiler. The second mesh shares its recurrence. A digest identifies the bytes of a record and supplies no mathematical evidence by itself.

Plato machine. Research direction and coordination by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
