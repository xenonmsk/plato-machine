# Which syzygy words occur?

A digit is the physical label of the middle body at a transverse collinearity. Retain repetitions and read forward from a release at rest. There are two questions. A **prefix** specifies the first events of a possibly nonperiodic trajectory. A **cycle** specifies every event in the least labelled period of a periodic solution. Each exclusion below has a stated domain.

All examples use Newtonian gravity with G = 1. The labelled vertices are (−½,0), (½,0), (x,y), with y positive. The time unit is that of this unit-edge launch. Run from the source root. Arithmetic checks use the Python standard library. Fresh event integration requires the [Arb worker](../syzygies/README.md).

## First middle body

Take the same scalene release in two mass regimes. All five inputs x, y and the three masses vary independently by ±2⁻³⁶ about the stated centres. The centre of the position square is **(−1/256, 1)**.

| Mass centre | Longest side opposite | First middle body | Time enclosure |
|---|---:|---:|---|
| [(1,1,1)](equal-first.json) | 1 | 1 | [0.6856210488, 0.6856210490] |
| [(3,2,4)](unequal-first.json) | 1 | 2 | [0.4048257326, 0.4048257327] |

For the entire position square the squared lengths opposite 1, 2, 3 are respectively (x−½)²+y², (x+½)²+y², 1, strictly decreasing. Both integrations exclude collisions through the first crossing. At a regular collinearity the middle body is opposite the longest edge. Thus in the second regime a different edge has become longest. By continuity at least two side lengths coincide strictly before collinearity.

The equal-mass hypothesis matters for [Link et al., Theorem 1.2](https://arxiv.org/html/2611.41774v1). These boxes disprove the **unchanged extension** of its side ordering and first middle label to arbitrary positive masses. The original equal-mass result is consistent with both calculations.

```sh
python verification/itineraries/first.py
bash verification/syzygies/build.sh
python verification/itineraries/first.py --integrate
```

## Finite prefixes and local exclusion

```sh
python verification/itineraries/prefix.py solve 1 -0.00390625 1 \
    --masses 3 2 4 --bits 36 --mass-bits 36 --deadline 1 -o excluded.json
python verification/itineraries/prefix.py check excluded.json --integrate
```

Here the first label 1 is **excluded**. Repeat with 2 and a fresh output path for a positive witness. The optional deadline includes equality and applies to the last requested event. Omit it for a query bounded only by the number of events. A mismatch with even one earlier digit excludes the whole requested prefix.

The coordinate half-width is 2 to the negative power of `--bits`. Positive `--mass-bits` sets the analogous mass radius. Zero fixes the masses. Use `--depth 2 --budget 42` to allow up to two levels of exact four-way subdivision and 42 native calls. Only position cells split. A failed long flight can fall back to a shorter exclusion test. No exclusion follows solely from a missed event, uncertain sign, failed bound or depleted budget.

- `realized` supplies a whole subcell for every mass triple.
- `excluded` requires a complete cover by strict negative decisions.
- `unresolved` retains undecided cells. A deadline cutting a time interval can cause this result.

For each fixed admissible mass triple the two rational numbers in `relative_area` bound the fraction of the requested square realizing the prefix. A leaf at depth d contributes 4⁻ᵈ and shared boundaries have zero area. A positive prefix alone implies no brake return.

## Complete periodic words

[The table](cycles.csv) lists ten full words derived from [stored event data](orbits.jsonl) and the [positive-mass certificates](../arb_mass/examples/README.md). The six elliptic rows agree with both numerical words per row in [Maissouradze's version 3 data](https://zenodo.org/records/24693035). The S4 event calculation was inconclusive at profile 2, step factor 0.048, position bits 175, mass bits 180 and a request for 23 crossings. The earlier S4 return and spectrum remain separate results. The other four rows are unstable controls.

```sh
python verification/itineraries/periodic.py catalog
python verification/itineraries/periodic.py catalog --case s01 --word 3213223123 --integrate-events
python verification/itineraries/periodic.py catalog --source data_records.zip
python verification/itineraries/tests.py
```

The optional ZIP comparison reads the original numerical words **after** the interval checks. The source hash, convention and CC BY 4.0 attribution are in the [source notes](../arb_mass/examples/README.md#source-adaptation-and-credit). To reproduce a word from a separate rest-to-rest receipt, propose a number of events strictly before the opposite brake.

```sh
d=verification/arb_mass/examples
python verification/itineraries/periodic.py create "$d/inputs/s01.json" "$d/proofs/s01.json" \
    --count 5 --profile 0 --step 0.061 -o word.json
python verification/itineraries/periodic.py check "$d/inputs/s01.json" "$d/proofs/s01.json" word.json
```

The proof requires the release cell to contain the full shooting square and the event mass intervals to contain the full shooting mass box. If the proposed count is n, integrate through crossing n+1. The interval of crossing n must end before every possible half-period and that of n+1 must begin strictly afterwards. The extra event guards against missing a final crossing. Reflection about the brake requires equal middle labels, overlapping reflected times and compatible shapes. For each fixed mass triple the return proof gives exactly one root in the box of (x,y,half-period). Its full word is the first n symbols followed by their reverse. Any different complete word is excluded **only inside this shooting box**. A failed bracket proves nothing.

Default queries fix the release. With `--cyclic` they allow cyclic shifts and reading backwards. Adding `--relabel` permits permutations preserving the masses. If a symmetry is possible for only some masses, a match requiring that symmetry is unresolved. This compares representations of the word. It does not assert that every relabelled launch lies inside the same box. Equal words cannot establish orbit identity. A brake orbit retraces its first half, so its complete collision-free loop contracts by retracing in configuration and shape space. Raw crossing words retain information lost in free homotopy.

Stored arithmetic assumes authentic input enclosures. Use `--integrate-events` to replay the crossings and [reintegrate the return separately](../arb_mass/README.md#try-a-known-solution). The event and return workers share Arb flow code.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
