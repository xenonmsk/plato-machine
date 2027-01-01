# Searching from rest triangles

Start three labelled point masses in the plane at rest. Fix the first two vertices and adjust the third until the bodies come to rest together again. Time reversal then supplies a candidate for a periodic orbit. The solver needs no period, reference table or central symmetry. Each mass is a positive input and the gravitational constant is one.

This is a **numerical** search. A miss can reflect a missed event, sensitivity to rounding or the finite search budget. A separate [positive-mass verifier](../verification/arb_mass/README.md) accepts a release triangle, ordered masses and a period estimate. The [chain workflow](inclusion.md) applies to equal unit masses with a compatible shooting representation.

## A starting point and a check

Use an [installed checkout](../README.md#run-the-generator) and a C++17 compiler. From an unpacked tree you can instead set `PYTHONPATH=src` after installing NumPy and SciPy. Use a new path for every output file. The following commands use a perturbed version of row 17 of the [2024 Sofia free-fall table](https://db2.fmi.uni-sofia.bg/3bodyfree/).

```sh
python -m trisolaris.rest solve --point 0.025745 0.334836 -o result.json
python -m trisolaris.rest solve --point 0.025745 0.334836 --release-only -o launch.json
python -m trisolaris.rest check launch.json
python -m trisolaris.rest cartesian launch.json
python -m trisolaris verify launch.json
```

The normalized positions are (−½, 0), (½, 0), (x, y) with y positive. The first command returns the launch, opposite brake, diagnostics and a full physical period near 2.2232297669. The ratio of the shortest side to the longest is about 0.581 at the start and 0.353 at the opposite brake. This tests a return between different triangle shapes. The second command exports just the input needed for the two checks. For other data use a JSON object with `x`, `y`, `T` and optional `masses` and `G`.

- `check` uses the supplied start and period without correction. Specify the same `--peak` used during search. It recomputes the maximum index and tests the half and full periods.
- `cartesian` integrates the twelve physical components using a separate SciPy DOP853 implementation. It accepts unequal masses and uses binary64. Close encounters or instabilities can defeat this lower-precision control. It does not search for earlier returns.
- The existing [general checker](diagnostics.md) accepts equal unit masses only. For a compatible record, try `python -m trisolaris prepare launch.json -o shot.jsonl` before interval verification. A failed conversion leaves the interval question open.

All commands return a nonzero exit code on invalid input or an inconclusive result. Corrected coordinates and periods are transported as decimal strings preserving the working precision. Their printed length carries no guarantee of accuracy.

## Physical coordinates and masses

Labels follow the order of the supplied vertices, including through reflections. A vertical base and a triangle on its right illustrate rotation, scaling, translation and reflection.

```sh
python -m trisolaris.rest solve --vertices 3 -3 3 1 4.682 -0.9892 --max-time 12
python -m trisolaris.rest solve --point 0.0027 0.4205 --masses 1 1.001 0.998
```

Use any noncollinear triangle whose first edge can be resolved. The first two points are fixed **at launch**. In the vertices interface the search horizon and correction radius use the input physical units. If the first edge has length L, the internal edge has length one and normalized times are physical times divided by L³ᐟ². The `physical_frame` field gives the reconstructed launch, opposite brake and period in the supplied frame, rounded to binary64. The `release`, `opposite` and `checks` fields always use the unit base.

For the unequal-mass example the period is approximately 1.78173114. Masses are ordered and converted to binary64. Very different mass scales can exhaust the floating-point range or make a correction ill-conditioned. With E equal to the full Newtonian energy, `T_star` means T |E|³ᐟ². This removes changes of length scale at fixed masses. It does not remove a change of masses.

## Interval verification

Use a release-only record. The independent variables of the interval solver are x, y and half the period. It reads a full period from the file. An accurate numerical correction helps, especially on unstable orbits.

```sh
python -m trisolaris.rest solve --point 0.0027 0.4205 --masses 1 1.001 0.998 --release-only -o release.json
bash verification/arb_mass/build.sh
python verification/arb_mass/prove.py release.json --profile short --radius-bits 85 -o proof.json
```

See the [example inputs and enclosures](../verification/arb_mass/examples/README.md) for the domains of the positive-mass results. To study a finite sequence of collinearities without a period estimate use the [syzygy cell verifier](../verification/syzygies/README.md).

## Adaptive searches

```sh
python -m trisolaris.rest scan --bounds 0.0025 0.0029 0.4203 0.4207 \
  --cells 2 --levels 1 --budget 2 --peaks 1 -o scan.json
```

Bounds are x_min, x_max, y_min, y_max. The initial square grid has `cells` subdivisions on each axis. For every sampled maximum, estimate a correction from the local Jacobian. Rank by the length of that correction plus the predicted distance outside the rectangle. Split up to max(cells, budget) highest-ranked cells into four in each refinement round. Reuse the old samples and try at most `budget` corrections, including failures. Each correction tracks its own maximum index.

The output reports the cumulative sites per round, unresolved scans, every correction attempt and retained records in the closed rectangle. An unresolved scan may have supplied some earlier events. The numerical repeat screen compares x, y and relative T to 10⁻¹² for the same peak and half-word. Opposite phases and relabelled records can represent one physical orbit. Never infer absence of a solution from a discarded cell or equate the number of retained starts with a number of distinct physical orbits.

## Changing the masses

Use a known solution as a starting point. The coordinates below are near the first [2025 Sofia free-fall entry](https://db2.fmi.uni-sofia.bg/3bodysym4860/).

```sh
python -m trisolaris.rest solve --point 0.0027 0.4205 --release-only -o base.json
python -m trisolaris.rest continue base.json --target 1 1.1 0.9 --steps 6 --budget 20 -o mass-path.json
```

The method interpolates the three masses along a straight line. It rechecks the initial release, predicts the next point by a secant when available, and halves the increment on a failed correction. Success permits growth by a factor of 1.5 up to the initial increment. The solver rejects changes of the sampled half-word, a displacement over the radius or a relative period jump of 10% or more. It returns the accepted samples and rejection log even when the target is out of reach.

The reference run reached the target with T near 1.842200317. The trajectory at each retained sample has its own numerical checks. A finite sequence of successes cannot establish an unbroken branch, uniqueness or stability. To retest the last sample separately, pass its `release` object to the Cartesian checker.

```python
from trisolaris import rest

seed = rest.solve(0.0027, 0.4205)
series = rest.continue_masses(seed["release"], [1, 1.1, 0.9], steps=6, budget=20)
if series["reached"] == 1:
    print(rest.cartesian(series["path"][-1]["result"]["release"]))
```

## Equations and limits

Let C be the mass centre and D = Σ mᵢ (qᵢ−C)·vᵢ. D is half the derivative of the moment of inertia about C. At a simultaneous stop its derivative is negative, since D′ = 2K − U where K is kinetic energy and U the positive gravitational potential sum. The solver starts after the release and follows downward crossings of D. See [Hristov et al., Appendix A.4](https://arxiv.org/html/2612.31057v1) for the search by inertia maxima. The present implementation uses derivatives of the six labelled velocity components and a two-column least-squares correction.

For the chosen event time τ, the derivative with respect to each release coordinate p is τₚ = −Dₚ/D′. The velocity derivative includes the endpoint acceleration times τₚ. The Taylor kernel carries the derivatives through the flow and event interpolation. The binary64 search switches to pairs of doubles near a root. It allows 24 iterations, eight backtracking fractions per iteration and at most 15,000 steps per flight. Very close approaches, nontransverse maxima and insufficient Jacobian rank can all cause a refusal.

A candidate is re-integrated with smaller step factors. The half-period test looks for a simultaneous stop and the full-period test runs uninterrupted from the original release, without resetting any state. The second half of the sampled collinearity word must reverse the first half. The Taylor state uses positions relative to the arithmetic mean. Pair accelerations are mass-weighted and the inertial frame is recovered using the stationary mass centre. The Cartesian control independently updates the three absolute positions and velocities.

| Numerical quantity | Taylor replay | Cartesian control |
|---|---:|---:|
| Maximum speed at T/2 | < 10⁻¹² | < 10⁻⁷ |
| Maximum position and velocity discrepancies at T | < 10⁻⁹ | < 10⁻⁷ |
| Relative energy and scaled angular momentum drift | < 10⁻¹³ | < 10⁻⁸ |
| Sampled distance between bodies | > 10⁻⁷ | > 10⁻⁷ |

Velocity errors are divided by the square root of the mean mass in the unit-base frame. Momentum and angular momentum are divided by the mean mass raised to 3/2. The Cartesian control also checks momentum and mass-centre displacement to 10⁻⁸. Area changes and extrema can be missed within a step. Earlier sampled maxima with speed at most 10⁻⁷ trigger a repetition warning by rejection. This test cannot prove that T is the least period.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
