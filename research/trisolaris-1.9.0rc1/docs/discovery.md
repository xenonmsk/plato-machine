# Searching across Euler catalogues

`discover` screens a local table of equal-mass Euler half-twists, constructs a queue of nearby phase pairs and checks each converged orbit by a separate [numerical integration](diagnostics.md). It keeps the failed attempts and comparison evidence. Each retained orbit needs its own existence and least-period checks. Several successes from one seed do not establish a continuous family.

## A two-seed experiment

Run these commands from the source checkout after [installation](generator.md#running-the-solver). The [example seeds](../examples/seeds.jsonl) are binary64 approximations to rows 1 and 68 of the [Sofia Euler table](references.md#origin-of-the-seed). No tables are downloaded.

```sh
trisolaris discover examples/seeds.jsonl --max-m 9 --budget 0 --against data/starts.csv -o trial
cat trial/prospects.jsonl
trisolaris discover examples/seeds.jsonl --max-m 9 --budget 3 --against data/starts.csv -o trial --resume
trisolaris verify trial/candidates.jsonl
```

The first command screens both seeds. The next search reuses those results and tries three shots. A reference run gave the following numerical outcomes. Floating-point variation can affect convergence.

| Attempt | Seed | m | ell | Sign | Approximate T⋆ | Outcome |
|---:|---|---:|---:|---:|---:|---|
| 1 | S68 | 5 | 2 | + | 303.54370025 | Retained |
| 2 | S01 | 9 | 5 | + | 131.14724790 | Matches both brakes of catalogue entry `9_5_1` |
| 3 | S68 | 5 | 2 | − | 303.54370029 | Retained |

The two S68 candidates have the same sampled block of 42 labels and almost equal T⋆. Their best pairing of brake shapes still differs by about 0.00366 in normalized side length. The third entry in `attempts.jsonl` records this comparison under `result.period_neighbors`. A period-only filter would discard useful evidence.

## Supplying a catalogue

The [seed convention](seeds.md) fixes positions at (−1, 0), (1, 0) and (0, 0), with velocities v, v and −2v. Supply the full period T at this scale. The input files use UTF-8 and one record per line. Blank lines and lines starting with `#` are ignored.

| Format | Fields |
|---|---|
| `.jsonl`, `.ndjson`, single-line `.json` | One object per line with `vx`, `vy`, `T`, optional `id` and optional `masses` equal to [1, 1, 1] |
| `.csv` | Header containing `vx,vy,T` and optional `id` |
| Whitespace table, for example `.txt` | Three or four columns in order `vx vy T [T_star]`, no header |

The JSON and CSV formats also accept `T_star` or `Ts`. Supplied invariant periods must agree with T |3(vx² + vy²) − 5/2|^(3/2) to relative tolerance 10⁻⁸. The input is rounded to binary64. A second pass can use compensated arithmetic. Preserve the original catalogue separately.

`--start` counts data rows from 1, excluding the header. `--limit-seeds` defaults to 32 and includes invalid rows. Missing identifiers default to the row number. Give different seeds distinct identifiers. A repeated triple (vx, |vy|, T) is screened once per run because reflection reverses vy. Rejected rows retain their row numbers and reasons.

```sh
trisolaris discover euler.txt --start 101 --limit-seeds 50 --max-m 34 --budget 8 \
  --against data/starts.csv --against trial/candidates.jsonl -o next
```

## Selection and comparison

For each eligible seed the scheduler considers coprime pairs with 3 ≤ m ≤ `--max-m` and 0 < ell < m. It uses the [local predictor](seeds.md) to keep 0 < (π ell/m − θ)/β ≤ R², where R is the estimated search radius. With `--strategy short` (the default), smaller m comes first, then smaller predicted amplitude r. With `--strategy local`, the first proposal for each seed minimizes r over the requested range of m. Ties use smaller m and then smaller ell. The remaining proposals keep the short-first order. The two strategies enumerate the same set. Changing the strategy requires a new run directory. The search tries both signs for even ell. For odd ell a shift by m nodes reverses the sign in the phase template, so the default search tries only the positive sign. The template symmetry gives no uniqueness guarantee. Use `generate --seed` with `--sign -1` to try the other sign explicitly.

Each round takes one proposal from every seed that still has options. Within the round the order is m, r/R, then input row. These priorities balance short computations and coverage across seeds. They do not estimate a probability of success. The attempt budget includes failed shots. Seed screening, any internal continuation steps and numerical checks can take additional time.

Every candidate that passes the numerical checks without warnings is compared with earlier retained records and each optional `--against` file. Use a candidate JSONL or a [starts CSV](data.md) with `id,x,y,T_star`. The latter groups one or two phases per identifier. A single phase with `symmetry=equal_by_reversal` supplies both shapes. Other one-phase matches are flagged and kept.

1. Compare T⋆ with relative tolerance 10⁻⁷.
2. At each brake divide the two shorter sides by the longest and sort the ratios. Try both assignments of the phases, taking the smaller maximum absolute component gap. Require a gap at most 10⁻⁷ for a two-phase match.
3. Reduce the sampled full syzygy word to its shortest repeating block. Choose the lexicographically least cyclic shift over all body permutations and both time directions. A disagreement between available blocks prevents automatic merging with that reference.

A two-phase match with no block conflict goes into the journal as `near_duplicate` and stays out of the candidate export. The tolerances are screening choices. They may merge nearby roots or miss inaccurate copies. Crossings can be missed numerically. The comparison covers only the supplied files and previous retained candidates in the run. It establishes neither novelty nor equivalence.

## Reference run and limitations

The first 600 rows of the [Sofia Euler table](references.md#origin-of-the-seed) were screened in source order on Apple silicon with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. The same inputs were used across versions. The counts refer to the first failed check.

| Outcome | Version 1.1.0.dev0 | Version 1.2.0.dev0 |
|---|---:|---:|
| Eligible for a local predictor | 2 | 26 |
| Quarter-period brake or time | 221 | 210 |
| No resolved saddle-centre spectrum | 170 | 167 |
| Required section crossing missed | 111 | 110 |
| Derivative conditioning | 78 | 84 |
| Inconsistent amplitude or graph estimates | 11 | 2 |
| Reciprocal pair or phase | 6 | 0 |
| Singular matrix pencil | 1 | 1 |

The earlier screen accepted rows 1 and 68. The current screen accepted rows 1, 2, 3, 5, 6, 8, 9, 13, 14, 28, 33, 37, 39, 60, 68, 129, 131, 138, 154, 202, 228, 230, 250, 385, 388 and 399. Only 12 of these had a proposed phase with at most nine nodes. Eligibility concerns the local predictor. Even a numerically converged candidate still requires verification.

These are numerical screening outcomes. The sample is ordered, the cutoffs are conservative and a valid orbit can fail a check. The counts do not estimate prevalence or imply completeness. With the original four-column table saved locally, repeat the screen with `trisolaris discover euler_100_4860.txt --limit-seeds 600 --max-m 9 --budget 0 -o screen`. The command reads a local file only.

### Equal-budget search

The same 12 parents with available phases were given one attempt each. Both runs used the first 600 inputs, two workers, m ≤ 9 and the 165 archived starts for comparison. A retained record passed the separate numerical checks and the comparison filter. The counts depend on solver tolerances and the hardware.

| Strategy | Retained | Likely repeat of an archived entry | Shooting failed | Parent rows retained |
|---|---:|---:|---:|---|
| short | 2 | 1 | 9 | 28, 68 |
| local | 4 | 1 | 7 | 28, 60, 68, 131 |

For row 60 the (4, 3) correction left the local branch. Choosing (9, 7) instead produced a converged candidate. The [worked example](../examples/encounters/README.md) shows an interval inclusion from this parent. The [row 131 example](../examples/narrow/README.md) uses the (8, 7) choice. The two strategies have equal attempt counts here. Larger m can require more computation. The table is a descriptive test on one ordered sample, with no claim of general superiority.

```sh
for order in short local; do
  trisolaris discover euler_100_4860.txt --limit-seeds 600 --max-m 9 --budget 12 \
    --strategy "$order" --against data/starts.csv --workers 2 -o "run-$order"
done
```

## Files and recovery

| File | Contents |
|---|---|
| `manifest.json` | Input and package source hashes, environment versions, search settings and comparison tolerances |
| `seeds.jsonl` | One checkpoint per screened row with input, analysis or rejection reason |
| `prospects.jsonl` | First proposal for each active seed, in first-round order |
| `attempts.jsonl` | Attempt keys, full candidates when available, numerical checks and comparison results |
| `candidates.jsonl` | Retained numerical records in shooting order, ready for `verify` |
| `summary.json` | Counts, retained seed rows and sampled block frequencies, also printed to stdout |

The two checkpoint journals store a `key`, a `result` and a SHA-256 digest of the serialized result. The digest detects accidental changes. A numerical failure is recorded as `shooting_failed` or `verification_failed`. Warnings such as a possible shorter period go to `needs_review`. None of these enter the candidate export. A completed search can return zero candidates. A window containing only invalid rows produces a nonzero exit code. Check `retained` before invoking `verify`. The field `exhausted` refers only to the configured phase search.

Use a fresh output directory for each experiment. After interruption, repeat the same command with `--resume` and the same or a larger **total** budget. The input bytes, formats, comparison order, search settings, source hashes and recorded environment must match. Resume checks complete entries, retries an unfinished last entry and rebuilds the exports. The candidate file and summary describe completed passes and may lag behind the journals during a run. Keep one writer per directory and preserve the journals. For changes to inputs, code or the search window, start a new directory and compare against the previous export.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
