# Local rotation near an Euler seed

[twist.py](twist.py) measures the variation of the central rotation angle with the square of the amplitude. It uses the same Euler section as [the local generator](../docs/seeds.md). This is an optional numerical diagnostic for planar Newtonian dynamics with three equal unit masses and unit gravitational constant.

## Running the checks

Use a source checkout with the [Python dependencies and C++17 compiler](../docs/generator.md#running-the-solver). Run from the repository root. The bundled [example rows](../examples/seeds.jsonl) approximate rows 1 and 68 of the [Sofia Euler table](../docs/references.md#origin-of-the-seed).

```sh
export PYTHONPATH=src
python verification/twist.py examples/seeds.jsonl --row 1 -o first.json
python verification/twist.py examples/seeds.jsonl --row 2 --radius 0.0005 -o second.json
python verification/test_twist.py -v
```

Use `vx`, `vy` and the full period `T` in a JSON object. Optional fields are `id` and `masses`. For JSON Lines and CSV, select a one-based line or data row with `--row`. The diagnostic converts the three inputs to binary64. The report includes the values actually used and the SHA-256 of the selected input, with outer whitespace removed for JSON or canonicalized key order for CSV. Existing output files are protected.

The two examples should yield approximately −0.022061 and +18.648 in the normalization below. Their quarter-period crossing words are 12 and 1232312312. Results near a numerical threshold can depend on the compiler and linear algebra libraries.

To measure the effect of rounding the endpoints before centering, run

```sh
python verification/twist.py examples/seeds.jsonl --row 1 --delayed -o delayed.json
```

The delayed control uses the same offset and energy conventions, with the affine subtraction performed after binary64 export. Compare `gaps` with those in `first.json`. The second sampling pass depends on the quadratic graph inferred from the first, so its offsets can differ between modes. A nonzero exit with `status` set to `inconclusive` and `beta` set to null is an expected outcome when the diagnostic disagrees across grids. Invalid input, changed crossing words or a failed section calculation stop the run without a coefficient.

## Conventions

The reference point is (−1, 1, vx, vy) in [Euler coordinates](../docs/generator.md#shooting-equations) (a, b, u, v). Offsets are added and the fixed energy 3(vx² + vy²) − 5/2 is reconstructed in compensated arithmetic. The two flights are ordered direct, then transformed. Each ends at a downward zero of the dilatation in the time window from 0.94 to 1.10 times T/4. The reported section Jacobians include the change in event time. Their four rows give the real and imaginary parts of the shape and its time derivative.

Let A and B denote these Jacobians in flight order. The central mode satisfies Bv = λRAv, R = diag(1,1,−1,−1). Choose the positive imaginary eigenvalue, θ = arg λ, and a unit complex vector v in the brake phase. The linear displacement has the form r Re(exp(iφ)v). For an expansion written instead as 2 Re(zZ), the radii satisfy r = 2‖Z‖ |z|. Multiply the reported coefficient by 4‖Z‖² to compare coefficients of |z|² in the same chart and phase orientation. For the [built-in predictor](../src/trisolaris/_predictor.py) this factor is about 44.1562235. It applies to the first example only.

The implementation subtracts each base chart and its tangent evaluated on the offset while both are still represented by pairs of doubles. The cubic estimate divides by r³, so even a small absolute error before subtraction can dominate a small-radius test. Every call owns both reference charts. The native code accepts batches in any order without persistent trajectory state.

## Reading the output

Each of two 18-point angular grids has phases 2π(j + s)/18 with shifts 0.25 and 0.71. At each radius the first pass estimates the constant and second harmonics of the quadratic graph. The second pass evaluates the bent circle. Projection of its first harmonic onto a left null direction of B − λRA gives the angular coefficient in θ + βr². The `without_quadratic` value shows the effect of omitting the graph correction. Complex quantities are stored as real and imaginary pairs.

The initial radius defaults to 0.006. The default six levels successively halve this radius, giving 864 perturbed flights. The program checks the sampled maximum index and crossing word on both branches at every perturbation. It reports the smallest sampled clearance and largest relative event-time displacement at each radius.

Successive estimates b(r) give (4b(r/2) − b(r))/3. The reported β averages the two finest real extrapolations. On the final two radius pairs, the largest disagreement between shifts, largest drift between extrapolations on each grid, and largest absolute imaginary part must each be at most 10⁻⁶ |β|. Values with |β| ≤ 10⁻⁸ are unresolved. These are heuristic consistency checks. The phase grids use the same dynamics, and the two radius pairs share samples.

The estimates describe a floating-point seed on a moving section. They provide no interval bounds, proof of the exact seed, proof of absence of missed events or validation of all mixed third derivatives. An angle coefficient in these coordinates is sensitive to amplitude normalization. It cannot be treated as an invariant in canonical action coordinates without a justified coordinate change.

---

[AI assistance](../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
