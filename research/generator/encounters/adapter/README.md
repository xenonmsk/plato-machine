# Regularized Euler shooting

The adapter verifies the exact C++ source in this distribution. Supply a [Sofia Euler table](https://db2.fmi.uni-sofia.bg/3bodysym4860/) on the terms of Hristov and collaborators to regenerate the two illustrated candidates. The [local records](../records/) are sufficient for readback and physical replay.

Use a matching checkout or installation of Trisolaris with its C++ source files, NumPy, SciPy, a C++17 compiler and Python 3.12. Keep the three code files together. The extension reads the pinned physical Taylor source, checks the digest and builds temporary shared libraries. It never modifies the installed generator. Reuse one Python process to amortize compilation.

For an Euler seed file containing vx, vy and full period T, plus optional id and masses, run

```sh
python regularized.py seed.json 11 9 --sign 1 > candidate.jsonl
```

This example phase is for Sofia row 388. The default uses the original parent model and regularizes nearby pairs during correction. Add `--regularize-parent` if the parent's own close passages prevent screening. Use `--ordinary` to reproduce the paired control with numerical error reporting. The original energy, physical chart, section window and branch are retained. This long-period experiment only accepts a normalized return strictly above 120 and at most 4096. The output has status `numerical`. Verify a candidate with the original independent physical-time checker in `verification/arb_chain/prove.py` before claiming existence or least period.

```python
from regularized import FlightError, generate_from_seed

try:
    candidate = generate_from_seed(record, 11, 9, sign=1)
except FlightError as failure:
    print(failure.info)
```

A flight failure reports the zero-based node and leg, step number, physical time, last proposed physical increment, smallest recorded distance, the one-based body outside that pair, the time of that minimum and the number of local arcs. The ordinary lower step guard, exhausted integration window, failure to identify a transverse event and an unresolved close pass have different codes. A failure alone proves no collision and excludes no periodic orbit. The recorded distance at a guard is an observed value before termination.

The low-level `flights(seed, nodes, mode='full')` returns the usual endpoint array, sampled labels and a trace array with shape (nodes, 2, 33). Trace slots 9 through 12 are the four derivatives of the arrival time in physical units. Slots 16 through 19 omit the elapsed local clocks and are solely a negative control. Slots 20 through 29 record the last Cartesian launch of a step, including its nearest pair distance and the zero-based index of the remaining body. Slots 30 through 32 give localization failure details. Sample-only mode omits all derivatives. Labels have no interval guarantee. Different choices of initial sign or symbolic sequence need a separate test of physical distinctness.

The portable wrapper adds failure diagnostics after the comparison. It makes no change to the step selector or the acceptance logic. An exactly zero result from the binary64 subtraction with a negative physical slope is reported as `slope_cancellation`. The error payload includes both slope estimates and the last Cartesian state. This branch still rejects the flight. Other failed locator tests return `unresolved_slope` or `root_outside_step`.

## Direct reproduction from the official table

To test the two relevant entry points with a separately supplied official table, run

```sh
python example.py /path/to/euler_100_4860.txt --row 417 > shot-417.jsonl
python example.py /path/to/euler_100_4860.txt --row 388 > shot-388.jsonl
```

For row 417 the original propagation fails already on the parent. Row 388 fails on a proposed child. The command expects to see the guard, writes its details to standard error, and prints the regularized candidate on standard output. The reference normalized periods are about 680.2149384486485 and 915.1512405369382. Matching one rounded number does not identify a solution. To replay the saved inclusion use the precise candidate bytes tied to that receipt. If your platform gives a different candidate, start a fresh interval test.

The paired experiment accepts the physical matching rule used in the numerical atlas. It reports changes of the sampled quarter word in the diagnostics. The original strict continuation helper requires an unchanged sampled word. Both examples above had zero changes. Other phases can differ. Inspect this field before using a result as a candidate on a particular symbolic branch.
