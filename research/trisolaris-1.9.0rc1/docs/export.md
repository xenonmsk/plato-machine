# Exporting and comparing local certificates

Use `verification/export.py` to convert [local interval witnesses](inclusion.md) into free-fall coordinates and periods. The default mode **assumes the stored flow enclosures and contraction bounds**. Add `--integrate` to replay each selected witness before writing any tables.

## Worked example

Run from the source checkout after [installation](generator.md#running-the-solver). The [two example witnesses](../examples/validation/README.md) correspond to different solutions with very close periods.

```sh
d=examples/validation
python verification/export.py "$d/pair.jsonl" "$d/row-1.json" "$d/row-2.json" --compare -o tables
```

Expect two certificates, four brake phases and two normalized starts. Both orbits pass the reversal test. The lower bound for the difference in T⋆ exceeds 3.41 × 10⁻⁸. The lower bound for the shape difference defined below exceeds 0.00365. All 200 comparisons with the archived catalogue separate.

For a fresh calculation [build the kernels](../verification/README.md#3-integrate-the-same-row-from-scratch) and run

```sh
python verification/export.py "$d/pair.jsonl" "$d/row-1.json" "$d/row-2.json" \
  --integrate --workers 4 --compare -o replayed
```

With your own results, supply the original candidate JSONL followed by one or more certificate files in the desired table order. A single object in a `.json` file is also accepted. Each witness selects the SHA-256 of one input line after removing surrounding whitespace. Reordering input lines preserves the match. Reformatting a line changes its digest. The program rejects ambiguous matches, repeated certificates and existing output directories.

## Scope of verification

In `assuming_stored_enclosures` mode the exporter checks the inputs, dyadic centre, posterior radius arithmetic, period bounds, distances to the submitted nodes and labelled brakes, and side bounds. It checks the brake disks for compatibility with the centre of mass, energy and reported clearance. It checks the supplied crossing word for consistency. The integer flow packet is absent from a compact witness. These tests alone cannot establish the packet digest, validity of the enclosures, contraction numerators or absence of earlier rest.

In `fresh_integration` mode the [interval verifier](../verification/certify.py) starts at the saved centre, rebuilds the packet and tests the full certificate for an exact match. This repeats the original implementation. Both modes rely on the physical reduction and the [arithmetic assumptions](../verification/README.md#arithmetic-assumptions).

## Output

| File | Contents |
|---|---|
| `phases.csv` | Both brakes of every certificate |
| `orbits.csv` | First phase of each certificate in argument order |
| `starts.csv` | Both phases unless a reversal inclusion proves congruence |
| `intervals.json` | Both phases, integer intervals, input and witness digests, reversal results |
| `comparisons.json` | Pairwise evidence, optional archive comparisons and printed-data distances |
| `manifest.json` | Counts, verification mode and SHA-256 digests of the other five files |

Select one certificate per candidate input. When two methods enclose a root for the same input, export them separately. The CSV columns follow the [catalogue conventions](data.md). Keep decimal fields as strings. The `row` column counts certificates. `input_row` in the JSON gives the original line. Missing, repeated or unsafe identifiers receive local labels. No equivalence between different certificates is inferred from a shared name or overlapping intervals.

Divide each `lo_num` and `hi_num` by the JSON denominator H = 2³⁹² to obtain a closed interval. The finer output grid avoids additional loss in the conversion. It does not improve the precision of the original disks. At each brake the code sorts lower and upper bounds for the three labelled side lengths separately, then divides the two shorter lengths by the longest. For normalized sides a ≤ b ≤ 1,

```text
x = (b² − a²)/2
y = sqrt(a² − (1/2 − x)²)
T_free = T_star / (1 + 1/a + 1/b)^(3/2).
```

The [conversion code](../verification/freefall.py) rounds bounds outward using integers. Printed decimals require common nearest rounding of both endpoints at the stated place and all coarser places, with positive ties rounded up. A blank decimal means no common rounding was established. Unresolved body order, reflection or significant-digit count also stays blank. Always retain the intervals.

## Separation and symmetry

Within a solution, the [reversal test](../verification/geometry.py) maps the posterior box through the reversed shooting chart and checks strict containment in the uniqueness box. Success gives `equal_by_reversal`. Separated shapes give `different_shapes`. Otherwise both starts remain and the symmetry is `unresolved`.

Between solutions, a strictly positive gap in the least T⋆ intervals proves separation under Kepler scaling. A second test takes the largest component gap in (a, b, x, y) across both brakes and minimizes it over the two possible phase assignments. A positive lower bound excludes congruence under relabelling, rotation, reflection, time translation and reversal. Both gap numerators use H. Either separation suffices for `distinct`. Overlap leaves the pair `unresolved`.

`--compare` checks the [stored catalogue](../data) and compares each local witness with all 100 archived enclosures. Even with `--integrate`, those 100 enclosures are assumed. The flag replays local witnesses only.

## Comparing printed starts

Add `--against data/starts.csv` or `--against free_fall.txt`. Repeat the option for multiple files. Use UTF-8 CSV with `x,y` and optional `T_free,T_star`, or a [Sofia free-fall table](references.md#comparison-data) with whitespace columns `x y T_free T_star`. Supply first-quadrant coordinates with the longest side equal to one. Euler velocity tables use a different convention.

For each phase the output bounds the smallest maximum-norm distance in (x, y) to the **printed numbers**. `minimizing_row` indexes the smallest lower bound, starting at 1. A second calculation expands each printed coordinate by half its last decimal unit, accounting for exponents and trailing zeros. The output lists overlaps with these sensitivity boxes. If T⋆ is present its minimum gap is computed separately. All gap numerators use H.

The half-unit model assumes rounding to nearest and gives no guarantee about the errors of the underlying computation. These comparisons cannot establish separation from unknown exact solutions or worldwide novelty.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
