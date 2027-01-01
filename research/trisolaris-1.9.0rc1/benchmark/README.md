# Quarter-period search experiment

Two separate programs share the same Taylor kernel, domain, stopping tolerances and time controller. One follows the three-stage design of [Hristov et al. (2025), sections 4.1–4.3](https://arxiv.org/pdf/2503.00432#page=6). The other uses the Trisolaris maximum-of-inertia corrector with a grid screen. The fixed-point kernel, coarse-to-fine scheduling and shared verification rules are local experimental choices. The authors' program was unavailable for these timings. Use the label **Sofia-style reconstruction** when referring to the baseline.

The source snapshot in this experiment is separate from the version 1.2 generator. That release has a binary64 bootstrap with compensated retries and numerical checks. The experiment uses a higher precision kernel in both arms. There is no use of the original 100-orbit continuation family in the timed search.

## Joint search and three-way comparison

Use [the standalone joint solver](joint-search.md) to search a custom rectangle with a checkpoint after each tile. The optional [three-way experiment](THREE.md) uses both detectors and both original methods on a new strip with the same acceptance gates. Follow the compiler and installation steps below, then run from a fresh directory in the source tree.

```sh
bash benchmark/build.sh
python benchmark/clocked.py trial3 --three --workers 2
python benchmark/score.py trial3 -o counted3
python benchmark/three_audit.py trial3
bash verification/build.sh --euler-only
python benchmark/audit.py trial3 --workers 4 -o checked3
python benchmark/three_report.py trial3 --audit checked3 -o report3
```

Allow 45 minutes plus startup, scoring and independent integration. Open `report3/index.html` locally. Pass `--reference euler_100_4860.txt` to the Cartesian audit for optional row matching after timing. The high-precision study below accepts this three-way audit as well. Supply the original timed directories as arguments to `python benchmark/strip_history.py` to check whether any recorded grid site or successful correction was inside the strip. Intermediate Newton iterates are not tested.

For the separate historical confirmation fixture, build the two earlier kernels in separate checkouts. Supply trusted local library directories in order, oldest first. The second command measures paired native calls on a single thread. These calls omit the surrounding finalizer and cannot measure a completed search. Both tools check equality of responses.

```sh
python benchmark/three_cost.py ../original/benchmark/build ../previous/benchmark/build benchmark/build -o costs
python benchmark/compare_calls.py ../previous/benchmark/build benchmark/build > paired-calls.json
```

## Run

Read [the protocol](PROTOCOL.md) first. The measured endpoint is a count of distinct numerical solutions per 900 seconds. The target precision applies to the return errors. It does not reproduce a publication to 100 significant digits.

From the source root install the package and the [verification prerequisites](../verification/README.md#3-integrate-the-same-row-from-scratch). The benchmark compiler must support 768-bit intermediate products. Use the supplied static libraries from your own GMP installation and set GMP_DIR to its prefix. On macOS use

```sh
bash benchmark/build.sh
python benchmark/test_methods.py
python benchmark/clocked.py trial --workers 2 --rounds 15 --seconds 30 --background
python benchmark/score.py trial -o counted
bash verification/build.sh --cartesian-only
python benchmark/audit.py trial --workers 4 -o checked
python benchmark/report.py trial checked report
```

Open `report/index.html` locally. For a post-run comparison pass `--reference euler_100_4860.txt` to the audit, using the four-column [Sofia Euler table](https://db2.fmi.uni-sofia.bg/3bodysym4860/). The timer takes no catalogue path. To reproduce a specific run match compiler, machine and dependencies, including the Python version. New output directories are required. Building the kernels, the untimed controls and the independent audit are outside the 900-second budgets. On Linux omit the macOS-only `--background` option. A different scheduling policy is a different experiment.

## Independent timing audit

The controller records elapsed time with an external monotonic clock. It also samples the stopped processes with `ps` and subtracts startup CPU usage. Each process counter sums work across its threads. The two clocks have different meanings. For comparison use

```sh
python benchmark/analysis.py trial --seconds 890
```

The audit reconstructs grid order and proposals from logged event records. It checks clock accounting, terminal values, root grouping at three resolutions, shared tiles and separate time cuts. It cannot replace reintegration. The optional [exposure report](../docs/search-exposure.md) uses the completed Cartesian audit. See [arithmetic and timing controls](../docs/fast-confirmation.md) to reproduce the confirmation comparison independently of the searches.

## What is measured

The controller creates fresh, isolated processes. Only one is runnable during each slot. The four-slot order is repeated 15 times. Loading the two libraries precedes the timing. The controller uses the monotonic clock, stops a process and waits for stop acknowledgement before waking the other. The final quantum is shortened to compensate for previous overshoots. The scorer rejects overlapping slots and counts complete records only, up to exactly 900 seconds on the respective clock. The timer records real elapsed time. It cannot isolate unrelated workloads.

Grid points use a common stencil and deterministic tile order. The program scans one tile including its neighbours, schedules eligible Newton attempts and writes results in proposal order. It waits for the group before advancing to the next tile. A slow attempt can delay later records. Thus the endpoint measures the entire pipeline, including scheduling. The common-prefix check considers only the first tiles for which both arms have recorded all proposals. Prefix yield and fixed-time yield answer different questions.

Both methods begin with the same three collinear positions and two independent velocity components. In the Sofia-style reconstruction a candidate is a local grid minimum of the smallest speed norm observed over the time window. The implementation examines the endpoints and downward zero crossings of the negative derivative of kinetic energy. The quarter-period system has six residuals and three unknowns. Trisolaris examines each downward crossing of the dilatation separately. Its correction uses two independent velocity variables and differentiates the time of the crossing. See [the event equation](../docs/bootstrap.md#from-a-maximum-to-a-brake).

Neither detector rules out an unresolved crossing within one step. The published fine-grid spacing is the final level in the planned sequence. Only levels actually reached can contribute. Comparing the numbers of visited grid points with the 19 million points in the article does not estimate completeness or speed relative to the authors' hardware.

The common polish uses higher precision and tests both the simultaneous stop and full labelled return. An earlier detected simultaneous stop triggers rejection. The separate audit evolves all three bodies at two working precisions and checks the raw return, the quarter-period brake and a set of possible subperiods. These numerical checks support a comparison of candidates. Only a successful [interval inclusion](../docs/inclusion.md) supports the corresponding local existence and least-period claims. The benchmark cannot establish priority.

## Further numerical checks after timing

For independent refinement install the optional `analysis` dependencies and build the [Euler kernels](../docs/euler-refinement.md). The following commands process distinct solutions after the clocks stop. The two-precision refinement reads no reference values.

```sh
python -m pip install '.[analysis]'
bash verification/build.sh --euler-only
python benchmark/precision.py checked --workers 2 -o refined
```

If the Cartesian audit included a printed Euler table, compare the resulting parameters to the five files downloaded from the [Sofia project page](https://db2.fmi.uni-sofia.bg/3bodysym4860/).

```sh
python benchmark/compare_tables.py checked refined \
  --euler euler_100_4860.txt --free free_100_4860.txt \
  --eigen res_eigen.txt --growth res_exponents.txt --words syzygies.txt
```

Matching the published decimal values is evidence of numerical reproduction. It does not prove the underlying mathematical claims, certify the Floquet multipliers or establish a worldwide discovery. Crossing labels are compared modulo rotations of the word, reversal and a uniform relabelling of the bodies.

## Experimental faster screen

```sh
python benchmark/sweep.py mixed --level 6 --workers 2 -o mixed-grid
```

The mixed program uses a state-only binary64 Taylor solver for the grid, Jacobians only for active corrections and state-only backtracking. It uses the same high precision finalizer as the timed experiment. This changes the precision of earlier calculations and can change the set of recovered roots. Its results are excluded from the matched race. To compare an equal prefix on one grid use `--tiles`. The other available modes, `sofia` and `trisolaris`, run a fixed grid with the original kernels. Whole-grid sweeps report scan, correction and validation time separately. They do not time the initial compile.

## Interpretation of stored data

- `config.json` identifies the machine, requested budget, scheduling and hashes of the programs and libraries.
- `slots.jsonl` records the external clock and power source after each slot. `finished.json` appears only on completion.
- One JSON Lines log per method stores scanned sites, selected proposals, rejections, full-precision results and completion timestamps. Detached processes are never reused.
- `source.sha256` in the score directory covers the run logs. The audit adds independent output and reference gaps. A gap in velocity and relative period below 10⁻¹⁵ is a numerical match with a printed row.
- `solutions.csv` and `checkpoints.csv` retain the time history. Keep decimal fields as strings. Extra digits are numerical working output.

The method has been implemented with AI assistance from Astra 6.2, Astra 6.3 and Sol 6.2. Credit Plato machine (by Konstantin Maltsev).
