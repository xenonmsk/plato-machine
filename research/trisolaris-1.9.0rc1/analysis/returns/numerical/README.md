# S2 numerical correction

The fixed mass order is **1, 0.7886, 0.4065**. At physical time zero set the three positions to (−½,0), (½,0), (x,y), with all three velocities zero. Use G = 1. The argument T is the full period estimate in these units. The calculation integrates to T/2.

Use Python 3.10 or later and Clang with support for extended integers. In this directory run

```sh
bash build.sh
python tests.py
python s2shoot.py 0.118347822865155 0.20881755346601 7.075291672027915 2 -o parent
```

Every run needs a new path. `launch.json` contains approximate x, y, T, the mass vector and G. The [positive-mass verifier](../../../verification/arb_mass/README.md) uses this input format. `flight.json` records the Newton history, the numerical residual, the state at the opposite stop and a crossing sample. Failed searches retain `failure.json`. The q argument is an even target for experiment tracking. It makes no assertion about primitivity or actual winding.

## Integrator

Use inertial relative vectors r = q₁ − q₃ and s = q₂ − q₃, followed by their velocities. For a positive trial step h, form the Taylor polynomials in the normalized time u = (t−t₀)/h. Rescale each of r, s, r−s by a power of two so its initial length is in [1, 2). For each rescaled vector a, the coefficients of d = a · a and b = d^(−3/2) satisfy

```math
b_n=-\frac{1}{2n d_0}\sum_{j=1}^n(2n+j)d_j b_{n-j}.
```

The acceleration uses the convolutions of b and a with the pair-specific scale restored. The step proposal uses the smaller of the local fall and crossing time scales. The trajectory carries the two fixed-time derivatives for x and y. The third column of the terminal velocity Jacobian is half the acceleration because the input is T. A damped Gauss–Newton step fits all four terminal relative velocities, of which three are independent at a nondegenerate zero-angular-momentum brake. The decimal linear solve uses 100 significant digits.

| Profile | Arithmetic | Fraction bits | Taylor terms for velocity |
|---|---|---:|---:|
| float | binary64 | 52 | 26 |
| middle | fixed 128 | 86 | 42 |
| wide | fixed 256 | 208 | 88 |
| deep | fixed 320 | 260 | 104 |

The Decimal print width describes the correction arithmetic. It does not estimate the number of correct digits. Even the fixed-point stages use truncation, finite range and heuristic step sizes. Intermediate overflow, close encounters, poor conditioning or a jump to another solution can invalidate the prediction. Compare different step profiles before selecting a point for interval verification.

## Events

`trial(x, y, T, profile, gradient=True, events=True)` returns terminal time and state, plus the fixed-time derivatives and sampled events. Each state uses (rₓ,rᵧ,sₓ,sᵧ,ṙₓ,ṙᵧ,ṡₓ,ṡᵧ). The same order applies to the derivatives. The event coordinates use sign changes in the oriented area (a) and the mass-weighted centre-of-mass dilation (d). A plus sign denotes a crossing from negative to positive. With `events="precise"`, the number of bisections uses the profile's fractional precision. Derivatives in an event record are evaluated at its fixed time, before the event-time correction. The precise endpoint of a flight may or may not appear as a sampled event, depending on the sign of its tiny computed residual.

The word lists middle-body labels up to T/2. The distance minimum samples step starts only. No event sample, velocity residual, shift, word or target q serves as a proof of existence, separation, crossings or least period.

## Direct trial and audit

The [plan](../plan.json) supplies two winding targets and eight guesses per target for each q. The [protocol](../protocol.md) defines the acceptance rules. The following commands use a clean directory and the binaries built above.

```sh
python review.py --extract launches
for q in 14 22 26
do
  for side in positive negative
  do
    python direct.py "$q" "$side" -o "$q-$side"
  done
done
python refine.py 14-positive-0 -o refined
```

The [stored observations](observations.json.gz) include **all 48 direct attempts**, the accepted Newton iterates through the middle profile, all failure reasons and four wide refinements. Iteration histories include the evaluated point before each step, the damping of any accepted step and the final evaluation. A failed line search has exhausted trial factors 1 through 1/256. The diagnostic “no descent in the launch window” refers to the correction step. The direct run used no hard launch-radius cutoff. The fixed modal windows were applied after correction.

`review.py` runs without rebuilding the solver. It checks the frozen seed order and SHA-256 bindings, iteration counts, handovers, numerical cone membership, invariant period shifts, and the consistency of the stored higher-precision records. It assumes the stored integrations. `direct.py` repeats the numerical search. `refine.py` starts from the recorded middle-precision solution for one attempt and repeats only the high-precision correction.

| q | Target | Starts | Failed correction | Numerical convergence | In target cone with expected sign and sampled word | CPU seconds |
|---:|---|---:|---:|---:|---:|---:|
| 14 | Positive | 8 | 4 | 4 | 1 | 5.508 |
| 14 | Negative | 8 | 4 | 4 | 3 | 5.547 |
| 22 | Positive | 8 | 6 | 2 | 0 | 7.857 |
| 22 | Negative | 8 | 3 | 5 | 4 | 12.712 |
| 26 | Positive | 8 | 6 | 2 | 0 | 10.584 |
| 26 | Negative | 8 | 5 | 3 | 3 | 16.237 |

Entries count attempts, including duplicates. A correction in the requested cone with the expected sign need not have the requested winding or least period. The 14-positive-0 and 14-negative-6 records, for example, give opposite numerical shifts and the same sampled word. The second corrected trajectory does not have the requested winding under the nearest-parent linear-mode convention. Some converged results are repetitions of the parent.

The timings sum the Python process and its children over each attempt, including the final numerical sample. They exclude compilation, constructing the plan and any interval tests. The two signs ran in parallel. Following the middle-precision screen, the four q = 14 attempts passing the cone, sign and sampled-word tests received separate wide refinements. These took an additional 115.346 CPU seconds in total. The unchanged input data allow a fresh run on another processor. Timings and binary64 convergence branches can vary.

Area and dilation events are saved in integration-step order, then by observable inside the step. Within each observable times increase. A dilation crossing and a syzygy can coincide. No common-event claim follows from their rounded times.


## Separate q = 14 exploration

[The offset experiment](offsets.json.gz) was designed **after** the direct screen. It does not enter the trial table. It uses NumPy and the interval dependencies of the [forecast](../forecast.py). The first grid alternated even and odd indices with one worker each and a 120-second CPU target per worker. They completed 806 and 303 launches. A second search close to the launch of index 223 stopped at the CPU reserve with 290 completed starts. The last in-progress attempt was interrupted, with no classification. The orbit screen retained 18, 22 and 6 trajectories in these three runs after convergence and a numerical duplicate filter. Those counts do not imply uniqueness.

```sh
python offsets.py --extract point-223.json
python probe.py 3600 0 2 --count 806 -o even
python probe.py 3600 1 2 --count 303 -o odd
python probe.py 3600 0 4 --count 290 --local -o near
python offsets.py --refine repeated
```

These commands fix the completed counts and raise the time cap to avoid using hardware speed to set the sample. The first command checks recorded inputs and recomputes the winding estimate for the selected refined point. It performs no shooting. The last command restarts the high-precision correction from the saved binary64 point. Each scan saves numerical failures. The screen rejects an initial terminal speed norm above 0.30. These heuristics cannot exclude any physical solution.

**Outcome.** The odd-index run produced a useful adverse case at index 223. The launch in the negative cone has estimated winding (9,3) but positive measured shift about 5.96857 × 10⁻⁹. The opposite brake lies in the positive cone in the same linear chart. On the original grid, index 329 approached the corresponding opposite end. The refinement had a terminal relative velocity norm below 4 × 10⁻⁵³. No intended negative-shift (9,3) candidate survived this screen.

At each sampled negative-slope dilation crossing following a multiple of 17 area events, normalize the shape and rotate the canonical momentum using the current edge. Multiply that momentum by the square root of the ratio of launch binding energy to parent binding energy, as length rescaling multiplies action by its square root. Reflect negative orientations. Apply the inverse linear mode matrix. For each complex mode, choose the phase increment in turns closest to its parent frequency and sum the increments over the half-flight. Double this sum by time reversal at the brakes. This is a section-based numerical diagnostic. The event test, phase lift, primitive count, and sign of the true return require their own enclosures.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
