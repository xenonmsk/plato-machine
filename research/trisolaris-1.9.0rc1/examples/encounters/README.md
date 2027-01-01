# Two brake orbits with close encounters

The first computation started with a rectangle of velocities and a time limit. It recovered a symmetric parent without reading a catalogue. A subsequent comparison identified the parent near Sofia Euler row 28. The second computation started directly from the [published input](sofia-60.json) for row 60. See [source conventions and credit](../../docs/references.md#origin-of-the-seed).

| Candidate | Phase pair (m, ell) | Least T⋆ rounded to 12 places | Distance strictly above | Primitive block length |
|---|---:|---:|---:|---:|
| [B44_2_7_5_1](grid.cert.json) | 7, 5 | 359.212322832048 | 0.0001765 | 34 |
| [S60_9_7_1](s60.cert.json) | 9, 7 | 538.664841989455 | 0.0004812 | 42 |

T⋆ is invariant under Kepler rescaling. Distance bounds use the respective shooting frames. A block is the shortest repeating part of the full middle-body sequence at collinearities. Its length does not determine the least physical period. Each linked witness encloses a solution **near** one line of [candidates.jsonl](candidates.jsonl). The [four normalized starts](starts.csv) use common rounding of the interval endpoints. Read the fields as strings.

## Search without an input period

Run from the [installed source checkout](../../docs/generator.md#running-the-solver). The following commands isolate the successful guess from a [10 × 10 grid](../../docs/bootstrap.md#search-a-rectangle-and-try-continuation).

```sh
trisolaris bootstrap --vx 0.64 --vy 0.36 --max-time 100 --peaks 2 -o roots
trisolaris discover roots/seeds.jsonl --max-m 7 --budget 1 -o follow
trisolaris verify follow/candidates.jsonl
```

The second maximum gives a parent near (0.64147761176238, 0.37534705681713) with period 66.31588374649. The local predictor then proposes (7, 5). The single-guess identifier starts with B1 instead of B44 because the index counts grid points. Floating-point arithmetic can affect convergence. Use a fresh certificate for any new file.

## Start with a catalogue entry

```sh
trisolaris generate 9 7 --seed examples/encounters/sofia-60.json -o second.jsonl
trisolaris verify second.jsonl
```

Both numerical checks use an integration of all three bodies with additional relative coordinates. The output includes energy drift and errors in the consistency of the two representations. To obtain a fresh interval witness for the second calculation, [build the verification kernels](../../verification/README.md#3-integrate-the-same-row-from-scratch) and run

```sh
python verification/certify.py second.jsonl --method extended --workers 4 -o second.cert.json
```

## Check the archived results

```sh
d=examples/encounters
python verification/export.py "$d/candidates.jsonl" "$d/grid.cert.json" "$d/s60.cert.json" \
  --compare --integrate --workers 4 -o tables
cmp "$d/starts.csv" tables/starts.csv
```

The command recomputes 32 flights, two contraction bounds and four brake configurations. Omit `--integrate` for a quick arithmetic check conditional on the stored enclosures. The two period intervals are disjoint. Each also misses every interval in the original 100, with minimum gap above 43.22. Comparison with that catalogue assumes its stored enclosures. The two examples are separate from the original data release and use a single [extended inclusion](../../docs/inclusion.md#extended-range-for-close-encounters).

For an additional comparison, the four phases were checked against the [three reference tables](../../docs/references.md#comparison-data) using [printed coordinate distances](../../docs/export.md#comparing-printed-starts). Each number below bounds the smallest maximum-norm distance in (x, y) from below.

| Reference | Rows | Lower bound |
|---|---:|---:|
| Hristov et al. (2024), free fall | 24,582 | 0.00056865 |
| Hristov et al. (2025), symmetric free fall | 4,860 | 0.00114223 |
| Li and Liao (2019), equal masses only | 30 | 0.00114223 |

No coordinate box overlapped after expanding the printed numbers by half a last-place unit. Rows can occur in more than one reference. These checks leave the possibility of prior discovery elsewhere open.

For an additional [Cartesian check](../../docs/precision.md#check-a-multiple-shooting-centre), use `python verification/cartesian_replay.py examples/encounters/candidates.jsonl examples/encounters/grid.cert.json --workers 4`. Repeat with `s60.cert.json` for the second witness. This checks physical states at two precisions and deliberately returns a numerical status.

## Inspect the motion

```sh
python examples/trajectory.py 1 --candidate examples/encounters/candidates.jsonl \
  --svg paths.svg --csv paths.csv --samples states.json
trisolaris verify states.json
```

Use row 2 for the second orbit. The CSV includes the dense accepted mesh and the second half by reversal. The JSON supplies restart states. Near a close passage, rounding the time by one unit in its last binary place can cause a large velocity discrepancy. The exporter avoids placing restart points in those regions and checks the resulting segments by reintegration. Neither export represents an interval enclosure.

Original witnesses, numerical candidates and start tables in this folder use [CC BY 4.0](../../data/LICENSE.md). Credit Konstantin Maltsev, *Trisolaris: two brake orbits with close encounters*, version 1.2.0.dev0, and identify the source commit.

---

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
