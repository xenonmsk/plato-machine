# Nine planar three-body motions

Each illustration follows three unit masses from simultaneous rest to their next simultaneous stop. The return retraces the outward path in reverse. All positions share one physical clock. Curves meeting on the page may correspond to different instants.

## Five Trisolaris shooting solutions

The atlas identifies each numerical trajectory by its source row, the number of shooting nodes, a coprime phase numerator and a sign. The last column gives the number of validated integration steps and links to the archived interval witness. Each illustration uses a separate numerical calculation.

| Record and display data | Starting family | Period at energy −1 | Rotation | Interval steps |
| --- | --- | ---: | ---: | ---: |
| [S0028_10_7_1](s0028_10_7_1.json) | Trisolaris, Sofia row 28 | 513.16046233786 | 72° | [12,809](replay/inputs/S0028_10_7_1.json.gz) |
| [S0002_15_8_-1](s0002_15_8_-1.json) | Trisolaris, Sofia row 2 | 355.94300310875 | 29° | [10,430](replay/inputs/S0002_15_8_-1.json.gz) |
| [S0068_7_3_1](s0068_7_3_1.json) | Trisolaris, Sofia row 68 | 424.96110231491 | 18° | [8,349](replay/inputs/S0068_7_3_1.json.gz) |
| [S1367_5_2_1](s1367_5_2_1.json) | Trisolaris, Sofia row 1,367 | 502.48698400885 | 8° | [9,846](replay/inputs/S1367_5_2_1.json.gz) |
| [S0919_9_1_1](s0919_9_1_1.json) | Trisolaris, Sofia row 919 | 856.83931253596 | 145° | [16,632](replay/inputs/S0919_9_1_1.json.gz) |

The two tables contain several identical row numbers. For example, S0002 is a published symmetric motion. S0002_15_8_-1 is a different, much longer shooting solution produced using that starting family. The normalized periods alone distinguish these two motions. A row label documents a search origin. The calculation establishes no continuous branch from that start and no priority over other catalogues.

## Four published reference motions

| Record and display data | Origin | Period at energy −1 | Rotation |
| --- | --- | ---: | ---: |
| [S1367](s1367.json) | Sofia Euler row 1367 | 100.49739746648 | 0° |
| [S0919](s0919.json) | Sofia Euler row 919 | 95.20436806090 | 0° |
| [S0002](s0002.json) | Sofia Euler row 2 | 23.72953240144 | 90° |
| [S0068](s0068.json) | Sofia Euler row 68 | 60.70874020998 | 42° |

## Sources

I. Hristov, R. Hristova, T. Puzynina, Z. Sharipov and Z. Tukhliev (2025), [Numerical search for three-body periodic free-fall orbits with central symmetry](https://arxiv.org/abs/2503.00432). The labels use one-based indices in the [Sofia Euler table](https://db2.fmi.uni-sofia.bg/3bodysym4860/). Credit for the initial Euler motions and the quarter-period construction belongs to the original authors.

Konstantin Maltsev (2026), *Trisolaris orbit atlas: equal-mass continuations from multiple Euler starts*, Plato machine. The five derived records are a selection of the 100 equal-mass Trisolaris atlas solutions. In the full atlas, 4,948 of the 4,950 pairs are separated by period and the remaining two by the geometry of the stops. These counts concern the 100-orbit atlas only. The [replay inputs](replay/inputs/) include the five shooting records and their original compressed certificates.

Both endpoints of each stored scale-free period interval round to the number in its table. The paths illustrate independently sampled Cartesian integrations after normalization, rotation and adaptive refinement at close encounters. The interval certificates concern the underlying solutions. The drawings and rounded coordinates have separate numerical accuracy limits.

## Reuse and disclosure

The original Trisolaris data and these derived illustrations are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) to the extent of the creator’s rights. Retain the attributions above, link the license and indicate changes. Source publications and their catalogues retain their own terms. The accompanying sampling code uses the [MIT license](replay/LICENSE).

AI systems, including OpenAI Codex, assisted with the underlying project, trajectory selection, visualization code and display checks. The archival records retain their original attribution. AI assistance does not constitute independent peer review.

[Reproduction and numerical scope](replay/README.md)
