# Period laws as inverse design tools

Source release candidate 1.9.0rc1. All examples concern planar Newtonian motion, G = 1 and binding energy one unless stated otherwise. The command line uses the full source tree. The smaller installable numerical package does not include the research data.

## A complete experiment

Two inner masses are 3 and 1. Choose 435 turns of the close pair and two turns of the outer body. What external mass makes the prograde and retrograde motions close after exactly the same time?

```sh
python lab.py transition 3 1 435 2 --mass 2
bash verification/clock_crossing/build.sh
python lab.py twins --pair 3 1 435 2 --output pair.json
python lab.py twins --verify pair.json --integrate
```

1. The [analytic comparison](../verification/fourier/README.md) guarantees a unique crossing in the stated rectangle. The first command encloses its mass between 2.00221 and 2.00458, rounded outwards. At exactly 2 the retrograde motion is shorter. The command uses stored bounds. Add `--replay` to redo the symbolic and rational comparison.
2. The sixth-order law supplies a numerical starting mass for the [inverse solver](../verification/equal_clock/README.md). Refinement and interval inclusion give a mass near 2.003186036207491 and a common least period near 2757.382861537. The file contains both labelled launches. The equality is at the true mass in the box.
3. The final command repeats the local flights. The affine parent cover is a separate input. A failed solve or undecided comparison gives no exclusion.

The first command is an inexpensive consequence of the theorem. At a zero the derivative of the mass with respect to q is $(M+c)/q$ times the ratio of the two opposite logarithmic derivatives, where M is the inner mass sum. They have the same leading magnitude and each has absolute error at most E. If A is a common lower bound on the leading magnitude, that ratio is enclosed between $(A-E)/(A+E)$ and its reciprocal. The program propagates the two endpoint roots and the middle fixed-mass root using these slopes, then intersects the three enclosures. An exact tie cannot be inferred from a query mass lying inside that intersection.

## Test a formula against fresh orbits

```sh
python lab.py theory --design --range 70 500
python lab.py theory --predict 32 2 51 5861 89 --fast
bash verification/asymmetric/build.sh
python lab.py theory --trial 32 2 51 5861 89 --fast --output trial
bash verification/anchor/build.sh
python lab.py anchor --solve 32 2 51 5861 89 > flight.json
python lab.py anchor --verify flight.json --integrate
```

Use a new output path. The design screen searches for disagreements between truncations before using trajectory outcomes. The flight check estimates Fourier norms. Meeting those limits establishes membership. Identity also requires a matching uniqueness domain and the correct frequency normalization.

The [first eight tests](../analysis/hypotheses/README.md) falsified the proposed universal success of the order-ten truncation on that set. The analytic order-eighteen calculation was then assessed on [four different, separately frozen comparisons](../analysis/hypotheses/holdout/README.md). It predicted all four signs correctly. These four comparisons are outside the twelve analytic profiles of the present Fourier proof. The held-out score is a finite experiment. No universal error rate or sign guarantee for a truncation follows.

The [matched cost trial](../verification/equal_clock/benchmark/README.md) compares starting from a mass midpoint with starting from the order-six formula. Both use the same correction and proof criteria. The latter used 24.51% less CPU time for three inverse targets, excluding an identical parent check. The gain was in correction. The interval inclusion phase alone took 3.52% longer. The trial measures neither catalogue throughput nor performance against other teams.

## Zero total angular momentum

```sh
python lab.py stationary --mass 1/8
python lab.py stationary --winding 9 -1
python lab.py stationary --winding 8 -1
```

[Stationary queries](../verification/j_replay/README.md) use masses (1,1,m), with m at most 1/4. The mass input and the winding input answer different questions. The shortest closed motion across the whole selected mass range occurs at a specific mass near 0.24829549. At exactly 1/8 a finite lower bound on a possible period is available. Eventual closure at that mass is unknown. To request an unrecorded mass build `bash verification/j_replay/build.sh`.

## Verification matrix

| Claim | Primary input | Additional check and its limits |
|---|---|---|
| Three rectangles and nine local crossings | [Fixed-point shooting](../verification/clock_crossing/README.md) | [Arb replay](../verification/cross_replay/README.md) with 64 cells, different force recurrence and chart. The two calculations share symmetry and initial centres. |
| Identification of the analytic family and uniqueness over each full rectangle | [Fourier membership](../verification/anchor/README.md) and [analytic comparison](../verification/fourier/proof.md) | Rational arithmetic and internal mathematical review. The second flight code does not independently verify the analytic argument. |
| Nine new equal-clock pairs | [Mass and launch enclosures](../verification/equal_clock/receipts.json) | Local replay with the original solver. The root is also unique on its rectangle by the separate comparison. No second integration method for all nine. |
| Cancellation, mass windows, shortest period | [Original inverse branch](../verification/fixed_j/README.md) | [Independent fixed-point calculation](../verification/j_replay/README.md) on shared inputs. The extension beyond 13/80 relies on the second method alone. |
| Local fold at zero momentum | [Original graph](../verification/zero_periodic/README.md) | [Jacobi-variable replay](../verification/fold_replay/README.md) with different arithmetic, jets and action quadrature. Its [spectral estimates](../verification/fold_replay/spectrum.md) are linear and local. |
| Orders ten and eighteen | [Frozen protocol and data](../analysis/hypotheses/plan.json) and [holdout](../analysis/hypotheses/holdout/plan.json) | Exact formal series and interval physical comparisons. The second test uses new inputs. It shares the shooting implementation. |

## Reproduction

Use Python 3.10 or later. From the source root run `bash verification/check_bridge.sh`. This treats interval enclosures and the stored higher formal coefficients as inputs. It recomputes the degree-22 predictor and the degree-33 action bounds, the three graph tests and the rational implications of the flight records. For fresh integrations see the individual modules above. Native builds use C++17, FLINT 3 with Arb, MPFR and GMP or Clang with wide integer support depending on the module. New inverse starts using the benchmark seed require a Unix-like Python environment. The optional fast rational backend uses python-flint. [Earlier inverse tools](inverse-lab.md) and [prior work](prior-inverse.md) remain applicable.

All results have been checked within the project. No external review, complete formalization or claim of priority is implied.

Plato machine. Research direction and coordination by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents. [AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
