# Three search strategies on one velocity strip

Protocol 3. Freeze before timing. Retain every outcome, including interruptions and negative results. This is a single local comparison of search strategies. The Sofia-style implementation follows the [published method, sections 4–5](https://arxiv.org/pdf/2503.00432#page=7) with local choices for grid scheduling, numerical representation and verification. The authors' executable is unavailable.

## Region and inputs

Use three equal unit masses, G = 1, positions (−1,0), (1,0), (0,0) and velocities v, v, −2v. Require 150/256 < vx < 156/256 and 54/256 < vy < 171/256 for both grid sites and accepted roots. This is a strip between two columns of the older level-7 grid. The prior two timed comparisons have no logged grid sites or accepted solutions inside. The choice uses the spatial extent of old scans. It is not a random sample of all velocities. Prior integrations could have crossed the strip during Newton iteration.

Require E = 3‖v‖² − 2.5 < 0 and scale-invariant period T |E|^(3/2) < 120. Use 1 < T/4 < 30/|E|^(3/2). The first grid has 231 sites. Level k = 9 through 14 uses spacing 3 × 2^(−k). Use the same dispersed 8 × 8 tile order as the paired experiment, clip the eight-neighbour stencil to the open strip, and reuse exact grid sites only within the active method's own run. A failed grid integration does not exclude a solution. No catalogue, checkpoint or initial period is available to any worker.

## Three methods

A is the Sofia-style reconstruction. Each flight provides its smallest detected six-component speed norm in the time window, including endpoints. Correct spatial minima with three variables vx, vy and t. B is Trisolaris. Keep distinct observed maxima of the moment of inertia. At each index, select spatial minima and differentiate the event time in a two-variable correction. C is the hybrid. Measure both event families from one integration per site. Use both filters on the same tile. Pair a speed-minimum proposal with the nearest inertia proposal at the same grid site if their event times differ by at most 2% of the speed-minimum time. Resolve ties by the lower inertia index. This is a scheduling heuristic. It does not equate two mathematical roots. Try the inertia correction first, with the other route on rejection. Keep unpaired proposals from both methods. A successful first route suppresses the second and may miss a different solution.

Use the same 0.35 speed cutoff, spatial tie breaks and increasing (speed, i, j, peak) order. A method attempts any given velocity and peak index at most once. Use index zero for the speed minimum. Count both corrections of a failed pair in work statistics. All preparation, failures, correction, polish and logging count against the same budget. Grouping and times are based on complete records emitted in proposal order. Unfinished or late records are excluded.

## Common precision

Use [the matched corrections and tolerances](PROTOCOL.md) and [guarded products](../docs/fast-confirmation.md) in all three arms. The Taylor orders are 44 and 88 at 128 and 256 fractional bits. The first Newton stage uses binary64 linear algebra and the same fixed-point flights. Reject a candidate before polish if it is outside the strip expanded by 0.0002 in each coordinate. At most ten quarter-period Newton updates each have norm below 10⁻⁵, and at most two full-period updates each have norm below 10⁻³⁰. This preliminary exclusion leaves a margin for rounding. Apply the original high-precision tests and enforce the open strip again on the final coordinates.

Require the quarter-period velocity norm below 10⁻³², the labelled full-state return norm below 10⁻¹⁸ and maximum velocity displacement 0.06. Reject earlier detected simultaneous stops. Group roots with relative T⋆ difference below 10⁻¹⁰ and absolute differences below 10⁻¹⁰ in each of the shorter normalized sides at rest. The primary count is numerical. No evidence of priority, completeness, certified minimum period or global absence of collisions follows.

## Resource allocation and reporting

Use three fresh processes. Only one process runs at a time. Give each two worker threads with single-thread BLAS and normal scheduling. The earlier experiment ran in background mode and used a different grid. Do not compare absolute yields across regions. Start on external power and log transitions, load and process CPU time. Before timing, load the libraries, create the worker pool and suspend each process. The external monotonic timer schedules ABC, BCA, CAB, CBA, BAC, ACB in succession five times. Every arm receives 30 slots of 30 seconds. Shorten the final slot for earlier overshoots. Score at exactly 900 seconds per arm. Timings include the overhead of resumption and stopping. A suspension or power interruption must be disclosed.

Independently reconstruct all proposal lists and scores. Report the union, intersections, CPU-limited counts at the smallest total CPU budget, 95% and 99% elapsed cuts, grouping at 10⁻¹² and 10⁻⁸ and common completed tiles. These are correlated diagnostics. After all clocks stop, re-integrate each method's distinct roots in Cartesian coordinates at 52 and 76 working digits. Compare with published values only after timing. Post-run checks can remove confidence in a result and cannot add discoveries. Report missing or failed checks.

Separately compare the finalizer on the four [historical controls](confirmation-inputs.json) with two foreground workers. Use kernel versions 0a39708, 3304cab, current, current, 3304cab, 0a39708, in that order. Report ratios of medians under the same protocol only if all outcomes, native inputs and responses agree. Two repeats cannot establish a portable speedup. The 100× target refers to the original four-input time, including its capacity rejection. It does not refer to the number of solutions per search or to interval certification.

Plato machine (by Konstantin Maltsev). AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2
