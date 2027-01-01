# Research questions and reproducible tests

The numbering follows [Hristov et al., Surveying three-body brake orbits, §4](https://arxiv.org/html/2612.31057v1#S4) and [§6.1](https://arxiv.org/html/2612.31057v1#S6.SS1). These are local computations and finite comparisons. A positive return, a finite itinerary and a prediction about a family have different evidentiary weight.

| Question | Evidence available here | Limit |
|---|---|---|
| 1 · Infinitely many collision-free periodic brakes at equal masses | [Cubic fixed-time derivatives](../verification/arb_jet/README.md) for local analysis. [Period comparisons](../analysis/families/README.md) across 27 parent starts | No uniform argument for unbounded periods. A fixed-time derivative still needs a section correction |
| 2 · Linear instability | [100 unstable atlas solutions](../atlas/README.md) and [unequal-mass elliptic examples](../verification/arb_mass/examples/README.md) on explicit parameter boxes | The seven examples have unequal masses. The universal equal-mass statement remains open here |
| 3 · Bounded aperiodic motions | [S2 cubic twist](../verification/normal_form/README.md) and the [intersection argument](brake-tori.md) for two-mode invariant tori | Uses an external KAM theorem. The dynamical conclusion requires the physical reduction and numerical bounds |
| 4 · Measure of hyperbolic escape | The [KAM deduction](brake-tori.md#physical-consequences-and-limits) concerns a positive-area set at fixed unequal masses | No numerical area estimate, global escape fraction or equal-mass conclusion |
| 5 · Size of the closure of periodic starts | [Finite packing](../analysis/families/README.md#finite-coverage-of-rest-shapes) gives a lower bound of 315 sets at maximum diameter 2⁻²⁰ for the represented shapes | This is one resolution in a normalized chart. No dimension or positive Hausdorff measure follows |
| 6 · Branching of the syzygy tree | [Interval witnesses](../verification/syzygies/README.md#branches-of-the-labelled-tree) for every one- and two-digit word in two mass boxes and 21 three-digit words in one box | Full labelled upper hemisphere. No arbitrary depth or connected-component result |
| 7 · Later syzygies approaching a triple collision | [Four directions](../verification/syzygies/README.md#four-approaches-to-the-equilateral-configuration), 108 finite comparisons across scales, including second and third events | A finite sequence of inequalities does not establish continuity, differentiability or a limiting exponent |

## What carries over when the masses change?

1. **The brake symmetry survives.** Time reversal fixes a start at rest. Two rest states and exclusion of intermediate rest still give a least labelled period. A permutation that exchanges unequal masses generally changes the physical problem. The [positive-mass proof](../verification/arb_mass/README.md) instead uses the three independent terminal conditions and conservation of angular momentum.
2. **The reduced spectrum can be easier to enclose than the full trace.** S6 is a useful test. Removing neutral directions before forming quadratic invariants gives two strict enclosures where the full-matrix calculations remain inconclusive. Both factorizations use the same enclosed variational flow.
3. **The choice of coordinates matters.** In the [ray comparisons](../verification/syzygies/rays.csv) a squared size divided by the initial displacement decreases, while its square root divided by the same displacement increases. A derivative conjecture must specify the target chart. The two directions at masses (2,3,4) also give different finite slopes.
4. **Geometry is a useful control on period forecasts.** In 5,254 within-parent comparisons the order by mean squared node displacement agreed with the order by absolute relative period shift. Of these comparisons 4,950 involve one parent. The [local action model](../analysis/families/model.md) uses the orientation of the central mode. It predicts the sign in all 200 selected examples. Both numerical shots in the [first prospective check](../analysis/families/model.md#a-prospective-test) failed. The observed pattern supplies a testable prediction, with no automatic extension to unequal masses.

## Other testable questions

- [Does the initial longest edge always determine the first middle body?](first-syzygy.md) Two verified cells separate the predictions. A separate analytical argument applies to each unequal mass triple.
- [Can two mass ratios be recovered from a release shape?](../verification/mass_path/README.md) Three small regions admit analytic local inversion. Varying the masses is essential.
- [Can the observed words be certified?](../verification/itineraries/README.md) Ten complete cyclic records and a finite-domain exclusion test are included. A raw sequence retains information lost by free homotopy of a retraced loop.
- [How many stable starts represent different orbits?](../analysis/sofia/README.md) All eight Sofia files were screened. Six starts have local interval calculations, giving five distinct solutions.

## Reuse and audit

Use the [comparison protocol](../performance/README.md) for kernel performance. The [stored mass receipts](../verification/arb_mass/examples/proofs) and [event records](../verification/syzygies/enclosures.jsonl) allow inspection of rational consequences without re-integrating the flow. Each module documents fresh integration. The modules share parts of the Arb implementation. A second evaluation using the same implementation gives a consistency check.

Original calculations and data tables on this page and in the linked research modules are covered by the [attribution licence](../data/LICENSE.md). Cite the [source datasets](references.md) and the [Maissouradze input release](../verification/arb_mass/examples/README.md#source-adaptation-and-credit) separately.

Plato machine (by Konstantin Maltsev) · [AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
