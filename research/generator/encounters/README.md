# Close encounters and a physical clock

The nearest pair in orbit 385 approaches within 2.413 × 10⁻⁹ of one another. An ordinary floating-point integrator can run out of admissible step sizes here. The search switches coordinates around the close pair and differentiates the elapsed time along with the state. The final interval solver uses physical time throughout. The [derivation](DESIGN.md) explains why dropping the clock term can spoil the derivative even when the position appears accurate.

## Three local inclusions

Time T⋆ is the least labelled period scaled by |E|³⁄². Distances refer to the original shooting frame. The distance intervals below enclose the global minimum over the period, using a positive bound throughout and an upper bound from a particular near turn. All entries use unit masses and G = 1.

| Parent, phase and sign | T⋆, rounded | Interval steps | Minimum pair distance | Contraction upper bound |
| --- | ---: | ---: | ---: | ---: |
| [385, (8, 7), −](records/S0385_8_7_-1.receipt.json) | 665.4420826536674 | 35,949 | [2.3305, 2.4126] × 10⁻⁹ | 0.126405 |
| [388, (11, 9), +](records/S0388_11_9_1.receipt.json) | 915.1512405369382 | 40,858 | [3.5155, 3.6400] × 10⁻⁷ | 0.102433 |
| [417, (8, 7), +](records/S0417_8_7_1.receipt.json) | 680.2149384486485 | 26,609 | [3.1848, 3.2955] × 10⁻⁷ | 0.964902 |

Here the integer pair is listed in program order (m, ℓ), giving angular step ℓπ/m. The check for 417 uses a weighted norm. In each case the trace test detects linear instability. The least-period argument uses the absence of intermediate simultaneous rest. The [comparison program](verify.py) tests 3 × 205 cross-pairs and three mutual pairs. The T⋆ gap exceeds 0.83246 in every test. The shape gap exceeds 0.008319 under either matching of the two stops. This says nothing about catalogues outside this comparison.

## Generate, check and replay

Run the following from the root of this Trisolaris distribution in the [installed environment](../README.md#run-the-generator).

```sh
python encounters/adapter/derivatives.py
python encounters/verify.py
python encounters/packets.py encounters/records/S0385_8_7_-1.receipt.json encounters/records/S0417_8_7_1.receipt.json
python encounters/arc_events.py encounters/records/S0417_8_7_1.receipt.json --read
```

* The first command checks finite differences on all four launch directions of a selected node of each candidate. It changes the local chart and step scale and deliberately omits the clock derivative in a negative control. On the reference machine the largest scaled discrepancy in the corrected derivative was below 5 × 10⁻⁸. Omitting the local clock gave errors above 88 on all three examples. These diagnostics check numerical sensitivity only.
* The second rebuilds the two brake shapes, checks the contraction and period arithmetic, checks the turn brackets and compares reference intervals. No physical flow is integrated.
* The third uses 32 saved replies from the interval solver. It verifies both digests on every leg, reassembles the shooting residual and derivative bounds and requires equality with the stored witness. It also rejects altered request and response digests. No packet set is supplied for 388.
* The fourth reconstructs the 464-event word for 417 from the stored records. Each of the 16 directed flights has 14 interior crossings. Joining the two flights at an Euler node adds one event. Eight nodes give 8 × 29 = 232 events between stops. The return by reversal gives the other 232. [The native observer](arc_events.hpp) uses an area enclosure on each Picard tube and tests the derivative when needed. A sign change must have a strict crossing slope and a unique middle body. Equal endpoint signs alone cannot exclude two crossings. The observer rejects unresolved steps.

To regenerate two numerical candidates from a separately supplied [Sofia file](https://db2.fmi.uni-sofia.bg/3bodysym4860/), see the [adapter examples](adapter/README.md). For a fresh physical replay after building the verifier, use one or more of the following commands. The final pair requires `FLINT_PREFIX` pointing to the C library installation and a suitable runtime library path. Those commands build and run a separate copy of the native flow with event observation enabled.

```sh
python encounters/verify.py --replay S0388_11_9_1
python encounters/turn_replay.py encounters/records/S0385_8_7_-1.receipt.json
python encounters/arc_events.py build
python encounters/arc_events.py encounters/records/S0417_8_7_1.receipt.json --replay
```

The turn replay integrates to two interior times enclosing a close pass. It checks all recorded endpoint data, including the two native request and response digests, and reports whether the executable is identical. The [rational calculation](turn_check.py) uses these endpoints and the global clearance to enclose a strict minimum inside the bracket. A different executable must still reproduce the bounds. The event replay requires matching physical replies and an identical event record. A failed equality test needs investigation.

## What the paired trial measured

[The 64-row ledger](benchmark.csv) preserves both outcomes for every parent. Run `python encounters/count.py` to check the pairing and compute the figures below. The limits are per method and parent. The CPU totals count actual search time for that method over the whole group.

| Group | Per-parent limit | Ordinary returns | Regularized returns | Ordinary CPU | Regularized CPU |
| --- | ---: | ---: | ---: | ---: | ---: |
| Four held-out parents | 150 s | 0/4 | 2/4 | 31.316 s | 98.978 s |
| Earlier integration failures | 60 s | 0/28 | 7/28 | 0.368 s | 259.056 s |

Each numerical acceptance required residual below 2 × 10⁻⁹, final correction below 10⁻⁸, matching physical joints and 120 < T⋆ ≤ 4096. The clock includes parent preparation, rejected proposals and correction. Import, compilation and ledger I/O were excluded. CPU times in the file are in nanoseconds. In the first group, rows 250 and 2063 had no admissible phase and remain in both denominators. The second group was selected for previous failures and the regularization also applied to parent screening. The two methods spent very different amounts of time. The observed counts do not establish speed or general search superiority.

Rows 385 and 388 were development examples. Row 417 was selected from the second group and subsequently enclosed. A further requirement of no sampled quarter-word changes would retain only 417 among the nine numerical acceptances. Changing a sampled word can represent a different trajectory or a change in detection. Neither outcome proves a continuation along a prescribed family.

The ledger permits a recount. It does not reproduce historical timings or the selection of earlier failures. The [adapter](adapter/README.md) provides a direct paired example on supplied seed data.
