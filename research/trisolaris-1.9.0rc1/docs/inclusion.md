# Interval verification of a submitted solution

The verifier seeks a collision-free periodic solution **near a specified set of shooting nodes**. It checks two labelled brake configurations, excludes earlier simultaneous rest and encloses the least period. The result is local to a fixed energy, frame and Euler chart. It does not certify the input decimals as an exact solution, the predictor, parent seed, phase choice, stability, family membership or priority.

## Run a calculation

Use the source tree and the [native build instructions](../verification/README.md#3-integrate-the-same-row-from-scratch). Use new output files. No packet or external catalogue is needed.

```sh
trisolaris generate 9 5 -o shot.jsonl
trisolaris verify shot.jsonl
python verification/certify.py shot.jsonl --workers 4 -o local.json --compare
python verification/certify.py shot.jsonl --workers 4 --replay local.json
```

Expect a local inclusion near T⋆ = 131.14724790. Comparison with the archived 100 separates 99 periods. Overlap with `9_5_1` is expected and does not prove identity. Replay starts at the saved integer centre, rebuilds the flow packets and compares the full certificate. A different preconditioner or integration step can prevent an exact replay. Preserve the original files and investigate any discrepancy.

For a [compatible brake or Euler start](diagnostics.md), run `trisolaris prepare start.json -o shot.jsonl` first. Keep the original record and normalization metadata. The interval claim applies to the resulting shooting coordinates. A general periodic trajectory can pass the numerical checks without having this representation.

For close encounters the direct box can grow too wide. For multiple candidates see [batch verification](batch.md). Try the segmented kernel explicitly. It takes longer and can also be inconclusive.

```sh
trisolaris generate 5 2 --seed examples/sofia-68.json -o branch.jsonl
python verification/certify.py branch.jsonl --method segments --workers 4 -o branch.json
```

Use `--row N` to select one physical line of a JSONL file, starting at 1. Without it the file must contain one JSON object. SHA-256 covers the selected bytes after stripping surrounding whitespace. Replay against the same input. The JSON printed to standard output is a short summary with approximate values. Keep the integer witness written with `-o`.

## Checks and failure modes

1. The verifier reads decimals exactly and checks unit masses, both rest states, node order, positive durations and the real velocity branch of the [shooting equations](validation.md#the-finite-problem). Required fields are `m`, `masses`, `velocities_at_both`, `energy`, `q0`, `q_stop`, `T` and `arcs`. If given, `Ts` and the full labelled `syzygy` word must agree. The optional `status` must be `numerical` and `G` must be one. The fields `id`, `seed`, `ell`, `sign`, `k`, `normalization` and `diagnostics` are descriptive metadata outside the proof. Other fields are rejected.
2. The energy is truncated toward zero on the grid 2⁻¹⁰¹. Modified Newton iteration refines the six unknowns at each node. The [centre finder](../verification/native/polish.cpp) drops radii. Its only output used for inclusion is the proposed centre.
3. The verifier re-integrates all 2m flights on the entire box and at its centre. The [direct kernel](../verification/native/interval.cpp) uses the catalogue's base enclosure. The [segmented kernel](../verification/native/segments.cpp) uses the method below. Both check positive separation, the open half-period without rest and collinearities. The final segment near a brake uses the sign of the derivative of the dilatation.
4. The [integer norm test](../verification/contraction.py) checks contraction into the box of radius ⌊2¹⁹⁷ / 10²⁴⌋ / 2¹⁹⁷. See [the period argument](validation.md#contraction-period-and-distinctness). The posterior bound applies to all six unknowns at each node. This check uses one inclusion. The 100 catalogue records have three additional refinements.
5. The [binding check](../verification/binding.py) transports positions across matched sections by ratios of corresponding complex edges. A complex disk encloses the accumulated rotation. Both labelled brake configurations must lie within 10⁻⁷ per body, in Euclidean distance in the submitted frame. Each node coordinate and duration must differ by less than 10⁻⁶. Relative errors for T and any supplied T⋆ must be below 10⁻⁷. Energy must agree to within 10⁻¹⁴ in absolute units.

A failed inclusion returns a nonzero status. Typical causes include a poorly conditioned Jacobian, an unresolved crossing, a close pass, an inadequate approximation or a mismatch of labels or units. Failure leaves the existence question open.

## Segmented enclosure

Each segment begins with a hull of the eight reduced Cartesian coordinates. The initial Jacobian of the local flow is the identity. Dyadic time steps are selected from the nominal state and then held fixed. Only the last step of a flight carries the interval uncertainty of its total duration. Its lower bound must be positive.

For each step the code bounds the state and variations in a tube Z satisfying the Picard inclusion. It adds the Taylor polynomial through order n−1 and bounds the order n remainder on the entire tube. This runs separately for the hull and nominal trajectory. The flow Jacobian is evaluated over the hull with the full time uncertainty. For the image of the centre, the final time error is bounded by the vector field over the tube times the duration radius.

At segment boundaries write a perturbation as a sum of direction vectors with coefficients in [−1,1]. For a Jacobian enclosed by M ± D, transform those directions by M and bound the componentwise residual by D times the input radii. For tangent columns the radii include the absolute value of the incoming centre. New axis-aligned directions absorb that residual, time errors and arithmetic rounding. This retains correlations across many steps. The terminal vector field supplies the time column of the shooting derivative.

The reference settings are 22 steps per segment, order 24 for the box and 42 for the centre. Each flight starts at step factor 0.04, with retries at 0.03, 0.022 and 0.017. The wide kernel uses checked 256-bit signed grid integers, 512-bit products and 197 fractional bits. Both methods share the physical reduction. See the [arithmetic assumptions](../verification/README.md#arithmetic-assumptions).

## Extended range for close encounters

The option `--method extended` uses the same segmented argument with 320-bit signed coordinates, 640-bit intermediate products and 229 fractional bits. Its settings are 14 steps per segment, order 28 for the box and 52 for the centre. The shooting box radius is ⌊2¹⁹⁷ / 10²⁸⌋ / 2¹⁹⁷. Before the matrix calculation the kernel output is enclosed on the common 197-bit grid. A midpoint is rounded down, its discarded fraction is added to the radius, and the radius is rounded up. The lower bound for squared distance is rounded down.

Near an interior joint, an entire terminal step may fail the componentwise test for motion. Every exact joint has zero dilatation by construction. If the slope of the dilatation stays strictly negative through a terminal group of steps, then the dilatation is positive at every earlier time in that group. This excludes rest there. At the joint itself the interval kernel separately requires a velocity component to exclude zero. Failure of either test leaves the result inconclusive.

The [close-encounter examples](../examples/encounters/README.md) include one case recovered from a velocity grid without an input period. Use [the exporter](export.md) to recover normalized coordinates with common decimal rounding.

## Narrower boxes

If the derivative intervals are too wide to establish contraction, rerun on a smaller box with additional guard digits. The [example from Sofia row 131](../examples/narrow/README.md) illustrates the procedure. Build the optional kernels with a Clang toolchain supporting 768-bit intermediate products.

```sh
bash verification/build.sh --narrow-only
python verification/certify.py shot.jsonl --method narrow --workers 4 -o narrow.cert.json
```

This mode uses 384-bit signed grid integers with 285 fractional bits, 14 steps per segment and Taylor orders 31 and 64. It allows two additional Newton corrections and tests radius ⌊2¹⁹⁷ / 10³⁴⌋ / 2¹⁹⁷. Conversion to the common grid rounds outward by the same rule as in extended mode. The smaller domain helps bound the derivative variation but demands a more accurate centre. A failure at either precision leaves the claim open.

## Reading the integer witness

For format `trisolaris.local.v1`, divide the following quantities by S = 2¹⁹⁷.

| Field | Meaning |
|---|---|
| `centre.E`, `centre.X` | Fixed energy and rows of six shooting coordinates |
| `box_radius`, `posterior_radius` | Tested radius and posterior upper bound in the maximum norm |
| `bounds.T`, `bounds.T_star` | Closed intervals for physical and scale-invariant least periods |
| `bounds.labelled_brakes` | Two triples of disks given as [real centre, imaginary centre, radius] |
| `bounds.normalized_sides` | The two shorter sides divided by the longest at each brake |
| `bounds.brake_distance_upper`, `bounds.node_distance_upper` | Displacement bounds relative to the submitted solution |
| `bounds.clearance_lower` | Lower bound on pairwise distance through the full orbit |

The contraction numerators have their own `contraction.denominator`. The packet digest covers computed enclosures, including crossing labels. A digest alone cannot verify the mathematics. The [two close periods](../examples/validation/README.md) provide a worked example.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
