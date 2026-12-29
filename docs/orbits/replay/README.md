# Replay the orbit illustrations

The [orbit notes and citations](../CREDITS.md) identify each motion. This folder is self-contained. Run these commands here with a C++17 compiler and Python with NumPy and SciPy. The verification script by itself uses the Python standard library.

```sh
python3 -IB check.py ..
python3 -IB render.py first
python3 -IB render.py finer --half-step
python3 -IB check.py first finer
```

Each renderer invocation expects a new output directory. On the reference system the nine pairs of files in `first` matched the supplied JSON and SVG illustrations byte for byte. Host, compiler and library differences can affect last-place rounding. The reference run used Apple Clang 17.0.0, Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. See [recorded output](report.txt). In the parent directory, `shasum -a 256 -c SHA256SUMS` checks the release bytes.

## Time and scale

In the inertial centre-of-mass frame, the force on body i is the sum of (qⱼ − qᵢ)/‖qⱼ − qᵢ‖³ over the other bodies. If the original energy is −e, scale positions by e, velocities by e⁻¹ᐟ² and time by e³ᐟ². These changes preserve the equations and make the energy −1. We apply one fixed proper rotation per orbit. Full period means the return of all three labelled positions and velocities.

For each symmetric start, integrate one quarter of the period from the Euler configuration. Reverse that path from rest to the Euler configuration. Follow it by its image under inversion with interchange of the first two bodies. The central velocities agree under this continuation. The second brake occurs halfway through the period. For each Trisolaris solution with m shooting nodes, integrate 2m directed legs, reverse the incoming legs, transport the labelling and orientation, and check position and velocity at the joins and stops. In both constructions use the exact time-reversal symmetry of a full stop for the second half of the visualization.

## Drawing

For N equal time steps, `points[i]` contains `[x1,y1,x2,y2,x3,y3]` at t = iP/N. There are N + 1 frames including the repeated endpoint. The upward Cartesian y-axis is flipped in the SVG. A common physical time for all bodies is essential. We use derivative-matched quintic interpolation of accepted states, with velocities and Newtonian accelerations at the ends, to generate display coordinates.

At close encounters, connect **all** the extra `detail` frames as well. The first component of each such frame is the fractional time index. The six remaining components are the simultaneous coordinates. Refinement halves a time interval when chord error at three interior samples or displacement relative to the closest pair is too large. The merged timeline is easy to construct.

```js
const frames = [...orbit.points.map((q, i) => [i, ...q]), ...orbit.detail]
  .sort((a, b) => a[0] - b[0])
const timeIndex = phase * (orbit.points.length - 1) // 0 ≤ phase ≤ 1
```

Locate the bracketing frames by their first components and linearly interpolate each coordinate against that index. Cycling through the merged frames by array position would introduce artificial slow motion at close approaches. The SVG draws just one traversal because the return retraces it.

## A close encounter on S0002_15_8_-1

This orbit needs an extra test. In the reference run the smallest sampled separation is approximately 6.66 × 10⁻⁶. Probing a chord at only three equally spaced interior points can miss such a short encounter. For every accepted integration state whose closest pair is below 2 × 10⁻⁵, the sampler checks all three interpolated positions against the integrator output. It subdivides chords until the maximum position discrepancy there is at most 0.002 of the simultaneous minimum distance, before decimal display rounding. This calculation uses physical timestamps. Giving each stored frame equal screen time would change the speed dramatically.

Energy is tested at two precisions. The native integrator measures the energy residual using a compensated two-component representation. The exporter requires its magnitude in normalized units to be below 10⁻¹¹. After conversion, rotation and rescaling of coordinates in binary64, evaluating the energy directly has a different conditioning. Perturbing a close pair by a distance h changes the potential by approximately h/r². The second check scales the tolerance by this sensitivity using the actual separations on every sample. For S0002_15_8_-1, the native maximum was about 2.19 × 10⁻¹⁹ and the converted estimate reached 1.03 × 10⁻⁵. Both are printed. The display data alone are unsuitable for estimating energy, forces or variational derivatives at such close approaches.

## What was checked

* Both endpoints of each stored source-period enclosure round to the reported period. The rescaled integration time agrees with this value to within 10⁻¹² in relative terms. The original interval verifier is a separate computation. This replay reads its stored bounds.
* On accepted solver states, maximum discrepancy between the numerical trajectory and the interpolated display chords was below 0.00025 of the larger coordinate span in the reference export. This is a finite sampling check. It does not bound the continuous error of the true motion.
* The second run halves the step-size factor of the same integration scheme. Maximum disagreement over the combined linear timelines in the reference comparison was at most 3.6 × 10⁻⁸ per coordinate. This comparison cannot rule out shared systematic errors.
* The checker uses exact rational arithmetic on the rounded JSON coordinates to minimize every pairwise squared distance on every merged display chord. Every minimum was positive. That property concerns the simultaneous positions in the displayed interpolation. It is distinct from interval exclusion of collisions on the true trajectory.
* The stored decimal inputs and interval records in `inputs` are a selection from Trisolaris. Each of the five continuation witnesses binds its source record by a SHA-256 digest. The renderer does not perform a new interval existence proof. No step counts numerical multipliers or visual crossings as proofs of new motions.

The sampling implementation adapts the Trisolaris midpoint integrator, records times and velocities, and adds a clock-aware polyline exporter. The [MIT license](LICENSE) covers the code. [Credits and data terms](../CREDITS.md) cover the orbit material.
