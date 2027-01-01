# The Trisolaris orbit atlas

[Explore offline](../site/index.html) · [One row per solution](orbits.csv) · [Both rest phases](phases.csv) · [Parent orbits](parents/README.md) · [Quantitative checks](summary.json)

This collection studies planar Newtonian motion with three unit masses, unit gravitational constant, zero total momentum and zero angular momentum. Each motion starts at rest. At the next simultaneous stop, time reversal returns the same bodies to their initial positions. The data contain continuation calculations from 26 different symmetric Euler starts. They are separate from the [original A01 series](../docs/data.md).

## Results and scope

All 100 records passed the [relative-coordinate interval test](../verification/arb_chain/README.md). The scaled Taylor calculations used 4,328 legs and 3,703,986 validated steps across the final witnesses. Each enclosed a locally unique shooting solution, excluded collision and intermediate rest, and bounded a least labelled period. Each return also passed a sufficient test for linear instability. This does not give the full spectrum or a nonlinear classification.

The invariant periods range from about 355.94 to 3,776.31. Eighty exceed 1,000. The 4,950 within-atlas pairs separate in the main records by period in 4,948 cases and by the two brake shapes in the remaining cases. Both comparisons of shapes allow interchange of the brakes. Four more precise [period enclosures](controls/period-pair/README.md) then distinguish all 4,950 pairs by period as well. All 10,500 comparisons against the earlier hundred and the five worked examples separate by period. The sampled sequences give 25 primitive blocks and 81 full strings. These are measures of symbolic variety, not counts of proven topological families.

In the two-phase table, x and y retain 26–37 and 24–36 decimal places, respectively. T_free retains 24–35 and T⋆ retains 34–45. These are place counts, not significant digits. Precision varies with sensitivity and the proof enclosure. The near-period supplement below provides additional digits for selected records.

## A test for orbit catalogues

Two of the most difficult records to distinguish are `S0028_41_30_-1` and `S0028_41_30_1`. The numerical integration sampled the same 1,394 collinearity labels on both trajectories. Both invariant periods round to 2103.9578887231701671761109583980233460. The original certified intervals bound their absolute difference by 4 × 10⁻³⁷. A separate [refinement of this pair](controls/period-pair/README.md) resolves the nonzero gap to about 2.15409 × 10⁻⁴⁷.

The two motions are distinct. At each brake sort the three sides of the triangle and divide the two shorter sides by the longest. Under either pairing of the two phases, at least one of the four paired ratios differs by more than 0.000648. This comparison is invariant under translation, rotation, reflection, scaling, relabelling and exchange of the two brakes. A period-only filter or an identical sampled word would risk merging two solutions. Run [the stored comparison](controls/check.py) to inspect the bounds.

## Choosing the data

| File | Meaning |
|---|---|
| [orbits.csv](orbits.csv) | One representative, normalized first brake, invariant period, origin, interval status, instability test and sampled symbolic block |
| [phases.csv](phases.csv) | Two independently normalized brake phases of each enclosed motion. Two rows do not necessarily mean two distinct shapes |
| [inputs.csv](inputs.csv) | Source row, predictor mode, phase pair, sign and digest of the numerical shooting input |
| [candidates.jsonl](candidates.jsonl) | Numerical nodes, durations, seed parameters, both rest positions, solver diagnostics and sampled labels |
| [numerical-checks.jsonl](numerical-checks.jsonl) | Two Cartesian controls per submitted chain, including physical gaps, sampled clearance and invariant drift |
| [proofs](proofs) | Compressed JSON records containing exact dyadic centres and enclosures, local box size, contraction, both endpoint charts, clearance and return traces |
| [controls](controls/README.md) | Cross-verifier identities, checks of longer motions and a uniform time-limited exclusion |

Import coordinates, periods, fractions, keys and symbolic labels as **text**. Spreadsheet applications and JSON parsers that convert all fields to binary64 may lose digits. In the first two tables the longest side of each brake has endpoints (−0.5,0) and (0.5,0). The third vertex has coordinates (x,y) with x and y positive. Reflect or permute each phase separately. The original physical labels are in the numerical shooting record.

Here T⋆ = T |E|^(3/2) with energy E in the same frame as T. If the longest side at a brake has length d, T_free = T / d^(3/2). The two unit-base periods can differ. For an enclosed record, the displayed entries are rounded only where both ends of the corresponding scalar interval round identically at that resolution and every coarser decimal resolution. The period-width column is the exact rational interval width. The distance bound uses the internal fixed-energy frame of the chain, before normalization of the brake triangle.

## Origin and scope

The parent data come from the [2025 Sofia table](https://db2.fmi.uni-sofia.bg/3bodysym4860/) of [Hristov et al.](https://arxiv.org/abs/2503.00432). The initial spectrum screen used the published multiplier moduli. Of 198 rows with two moduli printed as one, the first was set aside for A01. A numerical section and conditioning test retained 44 of the other 197. The selected shootings represent 26 rows. [The parent calculations](parents/README.md) separately check each of these source solutions.

In the identifier `S0068_7_3_1`, 68 is the one-based source row, 7 is the number of Euler nodes in the half orbit, 3 gives the angular increment 3π/7 and 1 is the starting sign. A local cubic prediction initializes multiple shooting. The correction retains all four physical variables and both leg durations per node. The predictor does not become a constraint on the final root. The label records how the candidate was obtained, not a proven bifurcation, a continuous family or a symbolic classification. The sampled crossing patterns of the two records from rows 2 and 3 differ from the simple prediction based on their parents.

A syzygy is an instant of collinearity. Its label identifies the middle body. The block column removes exact repetitions in the sampled label string, then minimizes over cyclic shifts, reversal and all six uniform relabellings. Numerical sampling can miss events. The strings do not prove topological equivalence. The count of distinct motions uses interval geometry and least periods instead.

Neither the input search nor the proof stage establishes priority over every existing catalogue. The parent starts are previously published. Every reported local inclusion is a finite statement about the equations in a specified neighbourhood. It uses no assertion of an infinite family, or of the completeness of any search. See [mathematical bounds and assumptions](../verification/arb_chain/bounds.md).

## Reproduction

From the root of a source checkout, use Python 3.10 or newer and install the project and its interval bindings.

```sh
python -m pip install '.[intervals]'
python atlas/verify.py
python atlas/controls/check.py
python -I atlas/parents/verify.py
python -I atlas/reproduction/paths_check.py
```

These commands inspect the stored records and reconstruct the reported comparisons without integrating trajectories. To repeat a fresh proof, install matching FLINT 3 development files and a suitable Clang compiler. See the [build and replay guide](../verification/arb_chain/README.md).

```sh
bash verification/arb_chain/build.sh --check
python atlas/verify.py --replay S0068_7_3_1 --workers 2
```

For every included row use `--replay all` and allow several hours. The proof starts from the supplied centre, recalculates both flights at every node and tests the fixed-point inequality. Identical output requires compatible arithmetic and libraries. A different enclosure from another build is a separate result and needs its own checks.

The separate [reproduction workflow](reproduction/README.md) covers candidate generation from a published Euler row, verification of all 12 Cartesian state components and [drawing the paths](reproduction/paths.md). Numerical output and a compressed visualization are unsuitable as interval bounds.

## Credit and licence

Plato machine (by Konstantin Maltsev) · [AI assistance](../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2

The original atlas data and derived verification records use [CC BY 4.0](../data/LICENSE.md). The [software licence](../LICENSE) applies to code. The original Sofia tables and other third-party materials retain their own terms. Please identify the release and credit the [source research](../docs/references.md) when using the data.
