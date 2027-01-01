# Positive-mass brake orbits

Each [receipt](proofs) covers a collision-free periodic solution near the indicated [input](inputs), with a least labelled period. All bounds below are rounded outwards. The symbol ρ denotes the half-width in x, y and half-period. The mass radius applies separately to each of the three masses, with all combinations allowed. The release and period usually depend on those masses. For each admissible mass triple, uniqueness holds in the stated shooting cube.

## Simple elliptic examples

The input names and ordered masses follow Guéorgui Maissouradze. The intervals for z₁ and z₂ certify two distinct reciprocal multiplier pairs on the unit circle **after reduction**. The computation also excludes every resonance kθ₁ + ℓθ₂ ∈ 2πℤ with 1 ≤ |k| + |ℓ| ≤ 4 on each listed box. The [proof](../README.md#linear-spectrum-and-finite-resonance-test) explains the neutral directions, the bounds on the characteristic polynomial and the scope of these results.

| Case | Ordered masses | ρ | Mass radius | z₁ | z₂ | Receipt |
|---|---|---|---|---|---|---|
| [S1](inputs/S1.json) | (1, 0.4201, 0.266) | 2⁻¹¹⁵ | 2⁻¹⁷⁶ | [-0.8742781, -0.8742737] | [0.9536946, 0.9536990] | [tight](proofs/S1.json) |
| [S2](inputs/S2.json) | (1, 0.7886, 0.4065) | 2⁻⁹⁵ | 2⁻¹³⁷ | [-1.1364441, -1.1364440] | [1.1336558, 1.1336559] | [medium](proofs/S2.json) |
| [S3](inputs/S3.json) | (1, 0.8406, 0.6322) | 2⁻¹⁰⁷ | 2⁻¹⁵⁰ | [-0.6703805, -0.6703804] | [1.1177448, 1.1177449] | [extended](proofs/S3.json) |
| [S4](inputs/S4.json) | (1, 1.4641, 1.668) | 2⁻¹⁹⁰ | 2⁻³¹⁰ | [-1.5624891, -1.5624890] | [1.8257532, 1.8257533] | [deep](proofs/S4.json) |
| [S5](inputs/S5.json) | (1, 0.842794, 0.931607) | 2⁻¹¹⁹ | 2⁻¹⁷¹ | [-1.6413844, -1.6413843] | [-0.6231884, -0.6231883] | [fine](proofs/S5.json) |
| [S6](inputs/S6.json) | (1, 0.751335, 0.698158) | 2⁻¹¹⁵ | 2⁻¹⁷⁸ | [-1.0044291, -1.0024956] | [1.4313867, 1.4333202] | [close](proofs/S6.json) |
| [S7](inputs/S7.json) | (1, 1.629698, 1.811153) | 2⁻¹²⁵ | 2⁻²⁶⁴ | [-1.1002425, -1.0999387] | [0.3480377, 0.3483415] | [high](proofs/S7.json) |

S6 illustrates why the choice of coordinates matters. The native trace and full rational minor tests leave the spectrum unresolved. Both factorizations of the reduced polynomial give a strict ellipticity test on the same interval half map. The integer field `simple` in the raw worker output describes only the native test. Read `arithmetic.spectrum.classification` and `arithmetic.spectrum.comparisons` for the combined conclusion and individual tests.

### Interpretation

The examples address the unequal-mass case of [Question 2 in *Surveying three-body brake orbits*](https://arxiv.org/html/2612.31057v1#S10). The survey already points to the numerical examples. The additional evidence here consists of local interval inclusions and explicit uniform bounds on the reduced multipliers. This leaves equal-mass stability open. It does not establish a nonlinear twist condition, KAM tori or statements about measure in Questions 3 and 4. These controls are separate from the orbit atlas.

## Unstable controls

The [rest solver](../../../docs/rest.md) produced approximations near [row 1 of the 2025 Sofia table](https://db2.fmi.uni-sofia.bg/3bodysym4860/) and [row 17 of the 2024 Sofia table](https://db2.fmi.uni-sofia.bg/3bodyfree/). These are `s01` and `row17`. The lower-case `s01` is the unit-mass control. The direct unequal-mass solve used the same starting guess as `s01`. The `target` release came from numerical mass continuation. Its receipt proves a small neighbourhood of the endpoint. The path from unit masses remains a sequence of numerical samples.

| Case | Ordered masses | ρ | Mass radius | Separation ≥ | T | Receipt |
|---|---|---|---|---|---|---|
| [row17](inputs/row17.json) | (1, 1, 1) | 2⁻⁸⁸ | fixed | 0.0003065877 | [2.2232297, 2.2232298] | [asymmetric](proofs/row17.json) |
| [s01](inputs/s01.json) | (1, 1, 1) | 2⁻⁸⁵ | fixed | 0.0095210122 | [1.7803915, 1.7803916] | [short](proofs/s01.json) |
| [target](inputs/target.json) | (1, 1.1, 0.9) | 2⁻⁴⁵ | 2⁻⁷⁰ | 0.0039306690 | [1.8422003, 1.8422004] | [short](proofs/target.json) |
| [unequal](inputs/unequal.json) | (1, 1.001, 0.998) | 2⁻⁸⁵ | fixed | 0.0093101778 | [1.7817311, 1.7817312] | [short](proofs/unequal.json) |

The separation lower bound holds at every time. The displayed T is the full physical period. T* and all the reciprocal index enclosures are available from `python audit.py` in the parent directory. [Build and replay instructions](../README.md#try-a-known-solution) cover all cases.

## Source, adaptation and credit

Guéorgui Maissouradze, [*Linearly stable free-fall periodic orbits in the planar three-body problem*](https://zenodo.org/records/24693035), part of the Zenodo release on the three-body and Thomson problems, version 3, 30 November 2026, DOI `10.5281/zenodo.24693035`. The S1–S7 source data and rounded comparison indices are used under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The adaptation keeps the ordered masses and coordinates from `papers/threebody/ics.tex` in `data_records.zip`. It uses twice the exact printed half-time for T. In S3, S6 and S7 this exceeds the separately rounded full period from `records/threebody/RESULTS_stable_freefall.json` by 10⁻³⁹. The tests compare the resulting intervals with the six-place values in `papers/threebody/summary.tex` only after the verification. The interval calculations and receipts are from Trisolaris.

To check the transcription offline, run `python check_source.py /path/to/data_records.zip` in the parent directory with the original Zenodo archive. The expected SHA-256 digest is `effd39908b692c327f18d1614d2d4878d957b09326af9b9dbeef37f0693688a9`.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../../docs/references.md#ai-assistance) by Astra 6.2 / Astra 6.3 / Sol 6.2
