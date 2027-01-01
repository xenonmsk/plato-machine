# Finding a seed without a known period

`bootstrap` starts from a guess for two velocity components. It searches for a simultaneous stop, adjusting both components and measuring the time of flight. The resulting period and velocities can be used in [local continuation](seeds.md). The search reads no orbit table, target period or precomputed predictor.

The method covers symmetric planar orbits with three equal unit masses and gravitational constant one. At time zero the positions are (−1, 0), (1, 0), (0, 0). The velocities are v, v, −2v. Every retained seed has passed an independent [numerical check](diagnostics.md). Existence, least period and novelty need separate evidence.

## One rough guess

From an [installed checkout](generator.md#running-the-solver), run

```sh
trisolaris bootstrap --vx 0.76 --vy 0.40 --max-time 100 -o roots
trisolaris verify roots/seeds.jsonl
trisolaris analyze roots/seeds.jsonl
```

The time ceiling bounds the flight from the initial line to the stop. The returned period can be up to four times this ceiling. For this guess the first maximum moves from about 25.14 to 70.21 during correction. Expect a seed near (0.79328299, 0.39707037) with T ≈ 280.844662 and T⋆ ≈ 14.57173741. It reproduces the first Euler example of [Hristov et al. (2025)](references.md#origin-of-the-seed).

In Python, choose the index of one maximum, counting from 1. This second example recovers an orbit close to row 24 of the same table.

```python
from trisolaris.bootstrap import correct_seed
from trisolaris import verify_orbit

seed = correct_seed(0.64, 0.24, max_time=20, peak=2)
print(seed["T"], verify_orbit(seed)["T_star"])  # about 50.51347 and 50.62963
```

An invalid argument raises `ValueError`. An unsuccessful search raises `ConvergenceError`, a subclass of `ValueError`. Both velocity components and the time limit must be positive and finite.

## Search a rectangle and try continuation

```sh
trisolaris bootstrap --vx 0.48 0.84 --vy 0.24 0.60 --grid 10 10 \
  --max-time 100 --peaks 3 --workers 3 -o grid
trisolaris discover grid/seeds.jsonl --max-m 9 --budget 2 --workers 2 \
  --against data/starts.csv -o follow
```

The grid includes both endpoints on each axis. Here the solver tries the first three detected maxima at each of 100 points, giving 300 attempts. The rectangle bounds the initial guesses. A corrected velocity can move up to 0.06 from its guess in Euclidean distance. Use a single component value and grid size 1 to hold one initial component fixed. The corrector can still change both components.

In a reference run 10 seeds survived the numerical and duplicate checks. All 10 were close to previously tabulated solutions. Comparing the output with the [Sofia Euler table](references.md#origin-of-the-seed) after the run gave the following matches. Both velocity components agreed within 10⁻¹⁰ and the physical periods within 10⁻⁹ in the stated units.

| Maximum | Matching table rows |
|---|---|
| 1 | 1 |
| 2 | 24, 28, 43, 71, 106 |
| 3 | 161, 472, 483, 485 |

In that run the continuation screen selected the seeds matching rows 1 and 28. The first led back to catalogue orbit `9_5_1`. The second gave a numerical candidate for (m, ell) = (7, 5) with T⋆ ≈ 359.212323. It passed the numerical checks and did not match the 100 entries under the [specified comparison](discovery.md#selection-and-comparison). This comparison says nothing about priority outside that table. Floating-point differences can change the number of converged guesses and the later selection.

## From a maximum to a brake

Let I = Σ |qᵢ|², D = Σ qᵢ·pᵢ, and K denote kinetic energy. The energy E at the Euler start is 3|v|² − 5/2. Newton's equations give

```text
I′ = 2D,        D′ = K + E.
```

At simultaneous rest D vanishes and D′ = E < 0. The solver therefore looks for downward zero crossings of D. Most such maxima are not brakes. For a crossing at time τ(v), the residual F contains all six Cartesian velocity components at that instant divided by √(−E). A brake requires F = 0.

The solver differentiates the Taylor flow with respect to both initial velocity components. At a transverse crossing the stopping time varies according to

```text
∂τ/∂vⱼ = −(∂D/∂vⱼ at fixed time) / D′.
```

The Jacobian of F includes this time correction and the derivative of the energy scale. A least-squares Gauss–Newton step reduces the velocity norm while tracking the same index of the maximum. The initial Euler state has a reversing symmetry given by a half-turn and exchange of the outer bodies. A brake at τ supplies time reversal about τ. Together they give a labelled period 4τ, which might be a multiple of the least period.

## Numerical safeguards

- Both velocity components must exceed 10⁻⁸ and −E must exceed 10⁻⁷. A sampled pair distance at or below 10⁻⁷ in units with E = −1 ends that flight. Each integration has a 6,000-step budget.
- The two-column least-squares problem must have rank two at relative cutoff 10⁻¹⁰. Each correction is capped at 0.02, with up to six halvings to obtain descent. The solver permits 12 such steps.
- Once the residual norm and estimated step are both at most 10⁻⁷, the solver repeats the flight with compensated arithmetic for the state and derivatives. Up to four evaluations are allowed. A correction larger than 10⁻⁵ at this stage is rejected. The final residual norm must be at most 10⁻¹⁰ and the estimated step norm at most 4 × 10⁻¹⁶. These are numerical stopping criteria.
- An earlier sampled maximum with scaled speed norm below 10⁻⁶ disqualifies a candidate. Separate DOP853 integration must confirm the quarter-period brake without a repetition warning. Sampling can miss crossings, close encounters and shorter periods. A change in the number of detected maxima can change the branch being followed.

## Reading a run

Use a new output directory each time. The default search tries one maximum per guess. The limits are 10,000 grid points, 64 maxima per point and 64 worker threads. Results are written in grid order with vy varying fastest. A completed scan with no retained seed writes its reports and returns a nonzero exit code.

| File | Contents |
|---|---|
| `manifest.json` | Input bounds, time and peak limits, environment versions and source hashes |
| `attempts.jsonl` | Guess, maximum index, outcome, correction diagnostics and independent checks where available |
| `seeds.jsonl` | Retained numerical Euler records with `id`, `vx`, `vy` and `T` |
| `summary.json` | Attempt counts, retained seeds, near duplicates and rejection reasons |

Within a run, two seeds are grouped if both velocity components differ by at most 10⁻⁸, the relative T⋆ gap is at most 10⁻⁷ and every normalized brake side ratio agrees within 10⁻⁷. The first match is kept. This heuristic can group nearby solutions or miss equivalent orbits. Identifiers are local to each scan. Assign distinct identifiers when combining runs.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
