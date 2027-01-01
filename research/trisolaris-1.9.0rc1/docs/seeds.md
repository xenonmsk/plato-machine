# Starting from an Euler orbit

Use an approximate periodic orbit as a reference for a local search. The input specifies one collinear instant and a period. The program estimates a phase increment and its dependence on amplitude, then constructs and corrects a sequence of collinear states. The new initial positions, flight times and brake triangles are outputs. No target orbit or catalogue lookup is needed.

This method covers a restricted class of planar Newtonian orbits with unit masses and gravitational constant 1. It needs a symmetric Euler configuration and a simultaneous stop a quarter period later. For general initial conditions or trajectories, start with `trisolaris verify`. For a compatible brake start, `trisolaris to-seed start.json -o seed.json` recovers the Euler data.

## Try two seeds

The [example file](../examples/seeds.jsonl) gives binary64 approximations to rows 1 and 68 of the [Sofia Euler table of Hristov et al. (2025)](references.md#origin-of-the-seed). These are previously known inputs. Run the commands from the source checkout after [installing the package](generator.md#running-the-solver).

```sh
trisolaris analyze examples/seeds.jsonl
trisolaris generate 5 2 --seed examples/sofia-68.json --sign 1 -o plus.jsonl
trisolaris generate 5 2 --seed examples/sofia-68.json --sign -1 -o minus.jsonl
trisolaris verify plus.jsonl
trisolaris verify minus.jsonl
```

Each `analyze` record has an `eligible` flag and a list of `reasons`. The command returns a nonzero exit code if any record fails. The generator accepts one seed at a time. In Python the same analysis is reused for repeated requests with identical velocities, period and worker count.

```python
import json
from pathlib import Path

from trisolaris import analyze_seed, generate_from_seed, verify_orbit

seed = json.loads(Path("examples/sofia-68.json").read_text())
report = analyze_seed(seed)
if report["eligible"]:
    candidate = generate_from_seed(seed, m=5, ell=2)
    print(candidate["Ts"], verify_orbit(candidate)["passed"])
else:
    print(report["reasons"])
```

To exercise compensated integration, use row 60 of the same Sofia table. Save this record as `s60.json`, then run `trisolaris generate 9 7 --seed s60.json --workers 3 -o s60-candidate.jsonl` followed by `trisolaris verify s60-candidate.jsonl`.

```json
{"id":"S60","vx":0.6142014193337977,"vy":0.16711269129118184,"T":41.11308705246359}
```

Approximate results for checking a local build are shown below. The last digits can vary with the numerical libraries and hardware.

| Input | θ/π | β | m | ell | Sign | Candidate T⋆ | Sampled word length |
|---|---:|---:|---:|---:|---:|---:|---:|
| S01 | 0.55983 | −0.0221 | 9 | 5 | +1 | 131.147248 | 90 |
| S60 | 0.78546 | −13.74 | 9 | 7 | +1 | 538.664842 | 378 |
| S68 | 0.39618 | 18.65 | 7 | 3 | +1 | 424.961102 | 294 |
| S68 | 0.39618 | 18.65 | 5 | 2 | +1 | 303.543700 | 210 |
| S68 | 0.39618 | 18.65 | 5 | 2 | −1 | 303.543700 | 210 |

The last two periods agree at the displayed precision. Their initial brake triangles differ. The ratio of the second-longest side to the longest is about 0.8413 for +1 and 0.8450 for −1. A period-only comparison could discard a useful candidate. Different signs can also lead to equivalent orbits.

## Input convention

```json
{"id":"S68","vx":0.7047123934275177,"vy":0.36464185869938703,"T":127.03477489450579}
```

At the Euler instant the positions are (−1, 0), (1, 0), (0, 0). The velocities are w, w, −2w with w = (vx, vy). Use vx > 0, vy ≠ 0 and a positive full period T in these units. The fixed energy is E = 3(vx² + vy²) − 5/2 < 0. The scale-invariant period T⋆ = T |E|^(3/2) appears as `Ts` in the output. Substituting T⋆ for T changes the section being tested.

Supply `vx`, `vy` and `T` as numbers or decimal strings. The solver rounds them to binary64. The optional `id` is a nonempty string or integer. Optional `masses` must equal `[1,1,1]`. The analyzer rejects unknown fields. Preserve the original high-precision inputs separately.

## How the screen works

1. Launch the two [Euler flights](generator.md#shooting-equations). Select the first detected downward zero of the dilatation in [0.94, 1.10] times T/4. This window restricts the search to the intended return. A flight stops after at most 4,000 Taylor steps and accepts up to 256 sampled crossings. At the seed, both endpoints must have maximum body speed at most 10⁻⁷ and relative time error at most 10⁻⁸. Their sampled crossing sequences must agree.
2. Let A and B denote the two returned shape charts including the shape velocities. Solve the generalized eigenproblem B′v = λ R A′v, where R = diag(1,1,−1,−1). The derivatives include variation in the stopping time. The reported `eigenvalues` are pairs [real, imaginary] for this matching problem. They describe a section map and should not be read as the full-period Cartesian spectrum. The screen needs one complex conjugate pair within 10⁻⁴ of the unit circle and with imaginary part above 10⁻⁴ in magnitude. The two real multipliers must have moduli below 0.999 and above 1.001, respectively, and product within 0.01 of one. The screen rejects a condition number of A′ above 10⁹.
3. Choose the eigenvalue with positive imaginary part and set θ = arg λ. Normalize its eigenvector to Euclidean norm one. Fix the phase so that the dominant component of diag(1,1,i,i) A′v is real and positive. The relative norm of the residual imaginary part must be below 10⁻⁴. The value of β depends on this amplitude normalization. The [fixed predictor](generator.md#parameters-and-continuation) uses 2 Re(z Z), so its β must be divided by (2 ‖Z‖)² to compare with this convention.
4. Sample twelve phases at each of two small radii. All sampled flights must reproduce the seed’s crossing sequence. The initial pair is (0.016, 0.008) when the condition number of A′ is below 10⁵ and (0.004, 0.002) otherwise. Subtract the affine part of the chart before projecting onto Fourier modes. Solve the constant and second harmonic equations first, then project the cubic first harmonic onto the left singular direction of B′ − exp(iθ) R A′ to estimate β. A pseudoinverse supplies the remaining first harmonic and a linear solve supplies the third. The report includes `sample_radii` and the two complex `beta_samples` in descending radius order. The extrapolated estimate is (4 β_small − β_large) / 3. The screen rejects a real part below 10⁻⁸ in magnitude, a change between samples over 15% or an extrapolated imaginary part over 5%, both relative to the absolute real part.

### Compensated integration

When roundoff may have obscured a saddle-centre pair, the solver can recompute the flights from their initial conditions. It stores each state and variational component as a pair of binary64 numbers and uses a fused multiply-add to recover product residuals. At a return, the time derivative of the dilatation is evaluated as 2K − U for kinetic energy K and positive potential sum U. This avoids subtracting large, nearly equal variational derivatives. Fourier probes need only the state and skip variational integration. The eigenproblem, Fourier fits and sparse linear solves still use binary64.

A retry must pass all original brake, spectrum and phase checks. The initial compensated radius pair depends on the condition number κ of A′.

| κ | Larger radius | Smaller radius |
|---|---:|---:|
| Below 10⁵ | 0.016 | 0.008 |
| 10⁵ to below 10⁸ | 0.001 | 0.0005 |
| 10⁸ through 10⁹ | 0.00025 | 0.000125 |

If a pair fails, halve the radii up to four times. The accepted estimates must come from adjacent radii. In both modes, the maximum absolute change in the graph coefficients must be within 15% of the largest extrapolated coefficient magnitude, with a denominator floor of 10⁻¹². The report includes `graph_relative_change`, `beta_relative_change`, `reciprocity_error` and `compensated`. The last flag records the arithmetic that produced the reported screen. Newton iteration can also switch to compensation if the residual stalls near zero. Its flag appears separately under `diagnostics`.

These are numerical selection criteria. Poor conditioning, close approaches, rounding and the choice of return can cause false rejections. A pass supplies a local predictor and leaves any theorem hypotheses unverified.

## From phase to initial conditions

Choose coprime integers 3 ≤ m ≤ 19,999 and 1 ≤ ell < m. With θ in radians, the trial amplitude obeys

```text
r² = (π ell / m − θ) / β,       0 < r ≤ max_radius.
```

For positive β, choose ell/m slightly above θ/π. For negative β, choose it slightly below. The empirical upper bound `max_radius` limits r to 0.8 and |β|r² to 0.18 radians. Relative to r, the quadratic and cubic corrections are bounded componentwise by 0.3 and 0.15 using the sums of coefficient magnitudes. It gives no convergence guarantee. The sign selects the initial phase. For j = 0, …, m−1, with X₀ the supplied Euler state, evaluate

```text
zⱼ = sign · r exp(iπ ell j / m)
Xⱼ(guess) = X₀ + Re(zⱼ v + zⱼ² c₂ + zⱼ³ c₃ + r² zⱼ c₁) + r² c₀.
```

Sparse Newton iteration enforces the full [multiple-shooting equations](generator.md#shooting-equations). On failure at larger amplitudes the solver may attempt six intermediate rational phases k/n, with km − n ell = ±1 toward the seed and 25 ≤ n ≤ 256. At each intermediate solution it fits a constant and twelve sine/cosine pairs to the correction scaled by r⁻⁴. The list of intermediate pairs appears in `diagnostics.continuation`.

A returned record follows the [candidate format](generator.md#reading-a-record) and also includes `seed`, `sign` and predictor diagnostics. The maximum chart residual must be below 2·10⁻⁹ and the maximum Newton correction below 10⁻⁸. Physical joint and brake errors must be below 10⁻⁷. Each final flight must have the same sampled crossing sequence as the seed. The Frobenius distance from the original template, divided by the distance of the template from the repeated seed, must be below 0.5. These checks help reject jumps to other solutions. They cannot establish branch identity, least period, collision avoidance or novelty. Keep the arcs for independent verification.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
