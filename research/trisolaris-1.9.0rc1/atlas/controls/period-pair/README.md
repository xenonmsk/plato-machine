# Separating two returns near T⋆ = 2103.96

Two shooting solutions originate at Euler row 28 of [Hristov et al.](https://db2.fmi.uni-sofia.bg/3bodysym4860/). The predictor uses 41 nodes and phase increment 30π/41. The two signs select different starting guesses. This example tests the risk of treating a rounded period or a symbolic pattern as an orbit identifier.

## The numerical and interval observations

Both numerical trajectories have the same sampled sequence of 1,394 collinearities. In the main atlas, their displayed invariant periods agree through 34 decimal places. The first interval comparison already separates the two shapes at rest under either pairing of the two brake phases. The maximum discrepancy among the paired, normalized side ratios exceeds 0.000648 even for the better pairing.

A higher precision evaluation gives the following rounded values. The final digits are conditional on the validity of the local interval computations.

| Record | Scale-invariant least period |
|---|---|
| [S0028_41_30_-1](S0028_41_30_-1.json) | 2103.9578887231701671761109583980233460248759079903801989938880503 |
| [S0028_41_30_1](S0028_41_30_1.json) | 2103.9578887231701671761109583980233460248759079903586580668454778 |

For the negative-sign period minus the positive-sign period, exact rational endpoint subtraction gives a gap strictly between 2.15409270425724 × 10⁻⁴⁷ and 2.15409270425726 × 10⁻⁴⁷. The [exact endpoints](difference.json) are authoritative. The corresponding relative difference is about 1.024 × 10⁻⁵⁰. The conclusion concerns this pair of periodic solutions. No asymptotic relationship, universal law or priority claim follows.

## How the calculation is linked

Each original witness supplies a numerical centre and a fixed dyadic energy. A numerical Newton correction proposes a new centre. The proof then recomputes every flight using the scaled Taylor implementation. The refined profile uses a 384-bit assembly, 298-bit Arb interfaces, position and tangent cutoffs 95 and 49, box radius 2⁻¹⁵¹, and step factor 0.071. Each half motion uses 59,882 validated steps. The new full box is strictly inside the earlier uniqueness box, so the refined root belongs to the same original solution. The earlier and refined estimates use the same physical reduction and flow algorithm.

For the invariant period, the arithmetic control sums all 82 durations, doubles the sum and adds the propagated posterior error. It independently squares the positive reported bounds to compare them with T²|E|³. This step uses rational arithmetic only. The power-law rescaling is identical for both records.

## A second integration mesh

A second run retained the refined centres and changed the working precision to 300 bits at the Arb interfaces, the two cutoffs to 88 and 50, the box radius to 2⁻¹⁴⁶ and the step fraction to 0.0745. Both [negative](S0028_41_30_-1.second.json) and [positive](S0028_41_30_1.second.json) boxes still fit in the original uniqueness neighbourhoods. The [repeated gap](repeat.json) remains positive and overlaps the first bound. These calculations share the same integration method. They test sensitivity to the mesh, precision and box size.

## A second pair and the complete period comparison

The other two entries that were separated by brake shape in the original atlas come from Euler row 656, with 35 nodes and phase increment 26π/35. The normalized shape gap exceeds 0.001636. Recentring at the same energy and using the refined profile gives a positive difference between the [negative](S0656_35_26_-1.json) and [positive](S0656_35_26_1.json) signs, strictly between 6.95764 × 10⁻⁴¹ and 6.95768 × 10⁻⁴¹. The [exact gap](difference-656.json) is conditional on these enclosures. This pair has one refinement mesh.

For each of the four entries the refined box lies strictly inside its original uniqueness box. Substitution of just these four interval estimates separates [all 4,950 pairs](separation.json) by invariant least period. Row 28 supplies the closest pair. The main CSV preserves the original, uniformly produced estimates. Use the refined files for comparisons at this scale.

## Verify

From the source root, install the [chain verifier dependencies](../../../verification/arb_chain/README.md). Use

```sh
python atlas/controls/check.py
python atlas/controls/period-pair/check.py
python atlas/controls/period-pair/check.py --second
python atlas/controls/period-pair/check.py --parent 656
python atlas/controls/period-pair/all_periods.py
```

The first command inspects the original shape separation. The remaining commands test containment, compute the two sharper gaps and repeat all pair comparisons using the stored enclosures. To repeat the interval integrations, build the native chain verifier, then run

```sh
python atlas/controls/period-pair/check.py --replay --workers 2
```

This last command checks the new centres and their period bounds. Reproduce the two earlier atlas proofs with `python atlas/verify.py --replay S0028_41_30_-1` and the corresponding positive sign.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
