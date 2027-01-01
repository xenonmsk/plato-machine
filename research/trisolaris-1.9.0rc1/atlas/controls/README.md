# Cross-checks and limits

## Independent flow evaluations

The [original integer verifier](../../docs/validation.md) and the [relative-coordinate Arb program](../../verification/arb_euler/README.md) use different dynamical variables, numerical implementations, derivative propagation and error bounds. They share the Newtonian model and symmetry assumptions. For two parent solutions the exact normalized posterior of the Euler proof fits strictly inside the other calculation's uniqueness box. The stored [row 1](S0001.match.json) and [row 68](S0068.match.json) receipts record successful fresh integrations on both sides.

To regenerate the underlying evidence, build the original interval programs and the Euler program, download the [original Euler table](https://db2.fmi.uni-sofia.bg/3bodysym4860/) and use the commands below from the source root. The second set of inputs comes from row 68. Omitting `--integrate` checks the alignment of the saved evidence only.

```sh
d=atlas/controls
python verification/arb_euler/bridge.py euler_100_4860.txt "$d/S0001.json" "$d/S0001.jsonl" "$d/S0001.cert.json" --integrate
python verification/arb_euler/bridge.py euler_100_4860.txt atlas/parents/S0068.json "$d/S0068.jsonl" "$d/S0068.cert.json" --row 68 --integrate
```

## Long motions and a second local series method

Three stored A01 cases were re-integrated using relative coordinates. For each, the new posterior fits inside the uniqueness box used by the original catalogue. The [first orbit](9_5_1.pure-arb.json) uses the all-Arb Taylor–Lagrange method. The [77-node](77_43_1.scaled.json) and [274-node](274_153_1.scaled.json) examples use scaled Taylor polynomials with Arb. Each trace test establishes linear instability of the enclosed solution. These checks do not cover all 100 original A01 entries.

For [S0068_7_3_1](S0068_7_3_1.arb-lagrange.json), a second proof using Taylor–Lagrange enclosures starts at the same exact numerical centre as the scaled proof. Its complete contraction box has radius 2⁻¹³⁷, strictly smaller than the scaled calculation's 2⁻¹¹⁹. The energy and branch coincide. The two methods therefore enclose the same solution. They share the relative coordinates, Picard tubes, flow composition and shooting equations. This is a check of two local series methods within one solver, not two independent implementations of the entire pipeline.

After [building the chain verifier](../../verification/arb_chain/README.md), reproduce a selected receipt on a matching build.

```sh
python verification/arb_chain/prove.py data/solutions/9_5_1.json.gz --replay atlas/controls/9_5_1.pure-arb.json
python verification/arb_chain/prove.py data/solutions/274_153_1.json.gz --replay atlas/controls/274_153_1.scaled.json
python verification/arb_chain/prove.py atlas/candidates.jsonl --row 2 --replay atlas/controls/S0068_7_3_1.arb-lagrange.json
```

## A close-period pair

For two different continuations from parent 28, an [additional interval refinement](period-pair/README.md) resolves a period gap smaller than the original enclosures. The two normalized brake shapes also distinguish the motions.

## Finite exclusions

For the closed cell centred at (0.347111, 0.532728) with radius 2⁻³² in each velocity component, [the cell receipt](long-cell.json) rules out simultaneous rest for the whole time interval required to reach a quarter-period brake with T⋆ ≤ 120. A broader test with radius 2⁻²⁴ was inconclusive. This excludes one event in this particular Euler chart and time window. It does not establish absence of other periodic motions. Recreate it from the source root with

```sh
python verification/arb_euler/region.py 0.347111 0.532728 --radius-bits 32 --through 120 -o cell.json
```

The [adaptive cover](cover.json) treats the same centre with a larger half-width of 2⁻¹² and a shorter period limit of 16. All four closed children pass. See [scope and reproduction](../../verification/arb_euler/README.md#adaptive-square-coverage).

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
