# S2 proposal comparison

The [protocol](protocol.md) specifies the launch windows, proposal order, retry rule, numerical cutoff and independent 42 CPU-second caps. This is a **retrospective** replay. Both denominators and their original outcomes were known when the comparison was designed. The methods use only the parent data to propose starts.

## Results on Apple M4

A completed trial counts as a numerical hit if its corrected launch is in its intended cone, the sampled half word matches, and the shift and velocity tests pass. The counts of positive and negative launches merge nearby hits in each run using a threshold of 10⁻¹⁰ in the maximum norm on x and y. A cluster can contain the wrong primitive period. Two clusters can also represent the same orbit. The last column is a separate match against the three specified stored refinements.

| Setup charge | q | Method | Setup CPU (s) | Completed | Hits | Positive launches | Negative launches | Matched histories |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| cold | 14 | ordinary | 0.002 | 17 | 0 | 0 | 0 | 0 |
| cold | 14 | forecast | 1.106 | 27 | 6 | 1 | 3 | 2 |
| cold | 14 | adaptive | 0.936 | 24 | 4 | 1 | 3 | 2 |
| cold | 22 | ordinary | 0.001 | 16 | 2 | 0 | 2 | 0 |
| cold | 22 | forecast | 0.954 | 21 | 4 | 0 | 2 | 1 |
| cold | 22 | adaptive | 0.979 | 17 | 4 | 0 | 3 | 0 |
| warm | 14 | ordinary | 0.001 | 36 | 0 | 0 | 0 | 0 |
| warm | 14 | forecast | 0.697 | 50 | 13 | 1 | 3 | 2 |
| warm | 14 | adaptive | 0.768 | 40 | 7 | 1 | 4 | 2 |
| warm | 22 | ordinary | 0.001 | 22 | 3 | 0 | 2 | 0 |
| warm | 22 | forecast | 0.598 | 29 | 6 | 0 | 2 | 1 |
| warm | 22 | adaptive | 0.444 | 31 | 9 | 0 | 4 | 1 |

Each row also has one censored attempt. Its CPU cost and outcome remain in the [raw archive](trials.json.gz). The count excludes it. Cold includes regenerating the forecast from stored parent bounds, where used. Warm repeats the search with setup measured separately. This is an accounting distinction. No restart or operating-system cache flush was performed. Each method occupied one worker. Other activity on the laptop varied, and worker priority was lowered during the warm round. Even CPU timings can depend on contention, thermal conditions and the scheduler. One pair of passes cannot establish a general speed ranking.

In the cold q = 14 runs the later verified pair appeared by 22.58 CPU seconds with the fixed forecast and by 36.23 with retries. The two methods spent different amounts of time before reaching the same prescribed seeds. The extra retries did not improve this time. At q = 22, the cold ordinary and forecast runs returned two negative launch clusters apiece, the retry run three. None returned a positive hit.

## What was checked after searching

The [audit](audit.py) reconstructs every seed and feedback decision, checks stage transitions, recomputes window and shift scores, and verifies cumulative CPU cutoffs. It compares the seed, complete recorded correction history, period, sampled word and residual against the [original numerical experiment](../numerical/README.md). Only identical histories qualify as matches. The checks then follow the additional high-precision refinement into the [positive](../examples/14-positive-0/launch.json) and [negative](../examples/14-negative-6/launch.json) q = 14 inputs or the [negative q = 22 control](../examples/22-control/launch.json). The latter has a [separate correction history](control.json). The [clock checker](../bounds/assess.py) rechecks the stored interval arithmetic, primitive marker count and shift at each of these three references. The shift test does not check the winding vector.

The last column omits other histories even if their final coordinates are close. A match is evidence that replay reached the same numerical proposal with a separately verified refinement. Failure to match proves nothing about a candidate. The number of unique certified solutions discovered within a cap cannot be inferred.

| Post-search operation | q = 14 positive | q = 14 negative | q = 22 control |
|---|---:|---:|---:|
| Wider numerical correction and diagnostics, CPU s | 26.46 | 26.41 | 78.62 |
| Original interval run including monitors, CPU s | 26.49 | 26.26 | Unrecorded |

The two q = 14 interval timings are shell user plus system CPU from the original side-by-side checks with the exact profile and radius exponent 148. Validation was outside the timed proposal budget. The selection of the three reference histories is retrospective. Adding their costs alone would omit screening, failed refinements and verification of other candidates.

## Reproduce

From this directory with the [parent analysis dependencies](../../../verification/normal_form/README.md) installed, the first two commands need no numerical worker. To measure again, compile the [numerical integrator](../numerical/README.md), then run all twelve arms in a new directory.

```sh
python tests.py
python audit.py
bash ../numerical/build.sh
python race.py measurements
python audit.py measurements -o results.json
```

The timed comparison ran on a source snapshot. Its protocol and source hashes were recorded before launching the workers. The local identifier is SHA-256 `a26f2e28fad33f4860d860d3d294fdf01c7e2e00251c21615c7f0674598b967a`. This is a local ordering record without independent timestamping. The snapshot preceded a change to the command-line classification of exactly zero shift in `direct.py`. The four imported functions are byte-identical and are hash-checked on replay. The comparison uses its own strict signed threshold. A new host or build can produce different timings and floating-point histories. The audit of stored runs assumes the recorded clocks and integrations.

Plato machine (by Konstantin Maltsev) · AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2.
