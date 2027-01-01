# Arb verification of symmetric Euler starts

This independent verifier takes a velocity pair and an approximate full period. It encloses a collision-free periodic orbit in the Euler chart, proves that its labelled period is least and tests a sufficient condition for linear instability. The separate rectangle test excludes simultaneous rest through a specified horizon for all velocities in a closed cell.

The model has three planar unit masses and unit gravitational constant. At time zero the labelled positions are (−1,0), (1,0), (0,0) and the velocities are v, v, −2v with v = (vx, vy). The search requires positive components and negative energy. The equations and symmetry reduction are described below. The [quarter-period search by Hristov et al.](https://arxiv.org/abs/2503.00432) provides the starting convention. The [example](seed.json) is a decimal approximation to [Sofia Euler row 1](https://db2.fmi.uni-sofia.bg/3bodysym4860/).

## Build and use

Use Python 3.10 or newer, C++17 and a FLINT 3 installation with Arb, GMP and MPFR development files. Build against matching headers and libraries. The reference build used FLINT 3.6.0 on arm64. If the libraries are outside the usual paths, set `FLINT_PREFIX` to the prefix containing `include/flint` and `lib` and configure your dynamic library search path. Otherwise the script tries `pkg-config` and the compiler defaults.

From this directory run

```sh
bash build.sh
python tests.py -v
python prove.py seed.json --profile short -o row1.json
python prove.py seed.json --profile short --replay row1.json
```

The JSON fields vx, vy and T can be strings. T is the full period in the Euler frame. A headerless text file with vx, vy and T in that order is also accepted. A fourth field T_star is ignored. For JSON Lines or a text file, `--row` selects a one-based physical line. Neither a catalogue index nor supplied stability data enters a proof. Do not round the input to an ordinary binary64 triple. This verifier expects a refined approximation close enough for the selected box.

Each success writes exact rational endpoints. The unknowns are vx, vy and the quarter duration. The box is centred at the numerical Arb midpoints. The decimal input must lie in the box. It is not claimed to be its exact root. The `T_star` interval encloses the normalized least period, T times the absolute energy raised to the power 3/2. The `distance` field is a lower bound on all pairwise distances in this frame. The `trace` and `trace2` fields concern the full return and its square on the eight-dimensional centre-of-mass space.

The output is a record of a computer-assisted proof. To verify it, re-integrate with a trusted build. The `--replay` option does that and requires exact agreement including the binary hash. Different compiler, library or platform choices can change the hash or the step sequence. On another build, rerun without `--replay` and compare the boxes and proofs. Comparing overlapping intervals alone cannot identify two solutions.

| Profile | Working bits | State order N | Tangent order M | Box half-width | Step proposal factor |
|---|---:|---:|---:|---:|---:|
| short | 192 | 52 | 32 | 2⁻⁸⁴ | 0.065 |
| standard | 224 | 68 | 42 | 2⁻⁹⁵ | 0.055 |
| tight | 256 | 82 | 50 | 2⁻¹⁰⁸ | 0.050 |
| close | 256 | 88 | 54 | 2⁻¹³⁰ | 0.050 |
| deep | 320 | 100 | 68 | 2⁻¹⁵⁰ | 0.040 |

A narrower box can reduce derivative uncertainty but demands a smaller centre defect. A failure is inconclusive. Unsupported cases include asymmetric shooting chains and unequal masses. This module does not decide priority or stability on failure of the instability test.

### Uniform exclusion on a velocity cell

```sh
python region.py 0.5 0.35 --radius-bits 16 --through 1 -o cell.json
```

For both components this uses the entered centre plus or minus 2⁻¹⁶. If the command succeeds, **no initial state in this entire closed cell reaches simultaneous rest** at any time from zero through the reported horizon. With binding energy e(v) = 5/2 − 3‖v‖², the horizon covers P / (4 e(v)^(3/2)) for every such v, where P is the requested normalized period limit. This rules out a quarter-period brake with normalized period at most P in that cell. Other symmetries, larger periods and general three-body periodic motions remain untested. The horizon bound uses the minimum e over the cell. Interval tubes cover all times between samples. Broad cells and long horizons can remain unresolved.

A longer finite-horizon control uses

```sh
python region.py 0.347111 0.532728 --radius-bits 32 --through 120 -o long-cell.json
```

The reference run covered 988 steps with a distance lower bound above 0.669. The same centre at half-width 2⁻²⁴ was inconclusive. The smaller cell has half-width 2⁻³² and covers only that precise velocity box. A periodic orbit that never reaches rest is compatible with this result.

## Identifying a root across the two verifiers

For a symmetric target, [bridge.py](bridge.py) can compare the root with a **one-node** inclusion produced by the original fixed-energy verifier. The default mode assumes both stored proofs. Add `--integrate` to regenerate both before checking containment. The original verifier requires its own [build and dependencies](../README.md).

The example below uses an output file for each stage. Choose new paths.

```sh
python prove.py seed.json --profile short -o short.json
PYTHONPATH=../../src python -m trisolaris prepare seed.json -o node.jsonl
python ../certify.py node.jsonl --method direct --workers 1 -o node.cert.json
python bridge.py seed.json short.json node.jsonl node.cert.json --integrate
```

If the Newton contraction has upper norm q and defect d, then the exact Euler root lies within d/(1−q) of the dyadic centre. Enclose its negative energy E and let λ = E/E₀, where E₀ is the fixed negative energy of the other calculation. Kepler scaling maps the root into the six-coordinate shooting chart as

```math
(-\lambda,\lambda,v_x/\sqrt{\lambda},v_y/\sqrt{\lambda},
 \tau\lambda^{3/2},\tau\lambda^{3/2}).
```

Both initial velocities coincide. The strictly positive x component selects the required velocity branch in the fixed-energy chart. Both directed flights start at the same Euler state and reach rest after equal times. The program evaluates bounds with exact rational arithmetic, enclosing square roots by integer bounds on a 512-bit grid. If this entire image lies strictly inside the second proof's uniqueness box, both proofs enclose the same physical orbit. A failed comparison is inconclusive. The test does not address arbitrary phase shifts or alternative label orders.

## Proof of the flow bounds

The implementation uses [Arb real balls](https://flintlib.org/doc/arb/index.html) and [Arb matrices](https://flintlib.org/doc/arb_mat/index.html). It has no dependency on the project's original dyadic shooting solver, its stored trajectories, derivatives or certificates. Floating-point quantities select a proposed step. Every accepted step size is represented by an Arb ball and all proof inequalities are evaluated with enclosures.

Write r = q₁ − q₃, s = q₂ − q₃, u = r′ and w = s′. The state order is (r, s, u, w), with x before y. For F(x) = x / ‖x‖³, the acceleration pair is

```math
a_r=-2F(r)-F(s)-F(r-s),\qquad a_s=-F(r)-2F(s)+F(r-s).
```

The initial state is ((−1,0),(1,0),3v,3v). Given step h, the program encloses the current state family X in a tube Z by testing strict containment of X + [0,h] f(Z) in Z, where f is the first-order vector field. Positivity of all three squared separations on Z makes the field smooth there. A solution cannot leave the tube and extends over the step. The two-sided terminal tube uses the same argument with [−ρ,ρ] for the time uncertainty ρ.

For a fixed h use the normalized time ξ = t/h. A difference vector x has squared distance D = x·x. For B = D^(−p/2), the differential identity 2DB′ + pD′B = 0 gives

```math
 B_k=-D_0^{-1}\sum_{j=1}^k\left(1+\frac{(p-2)j}{2k}\right)D_jB_{k-j}.
```

The force uses p = 3 and its derivative uses p = 3 and 5. The tensor is D^(−3/2) I − 3D^(−5/2) xxᵀ. For any smooth autonomous flow, the order-N Taylor remainder at ξ = 1 lies in the order-N coefficient evaluated over the full tube. This follows component by component from the real Taylor theorem and the flow property. The centre evaluation uses orders zero through N−1 and this remainder.

For the derivative, hold the step fixed. The tangent recurrence uses coordinates (δq, hδv). In these variables the coefficient matrix of the linearized system has off-diagonal blocks I and h²Da. The row-sum bound h²‖Da(Z)‖∞ < 1 implies that the tangent map throughout the step has norm at most exp(1) < 3. Let K be the order-M tangent coefficient computed with identity initial matrix at arbitrary states in Z. The normalized M-th derivative divided by M! at an intermediate time is the product of such K with the tangent flow up to that time. Thus a valid absolute remainder for every entry of row i is 3 times the sum of upper absolute bounds in row i of K. After unscaling, J encloses the derivative of the physical step for all starts in X.

The nominal trajectory is reset to a dyadic midpoint c at each step. The centre calculation supplies an interval d enclosing the local error Φ(c) − c_next. The mean value theorem gives the offset recursion Δ_next ∈ J Δ + d. The program multiplies augmented interval matrices with rows [J, d] and final row [0, 1] in a balanced order. Their upper left block contains the full variational product. The final column includes the initial rounding and all transported centre defects. Reassociation improves bounds without requiring invertibility of a step approximation. The tube input contains the entire segment from the nominal midpoint to each admissible state by induction. The shared Euler velocity perturbations enter both u and w with coefficient three. For a general rectangular state box the full eight-column map is used instead.

The terminal time shift is at most ρ. If a = ρ max(1, ‖Da‖∞) < 1/2 on the two-sided tube, its local derivative differs from identity by norm at most exp(a) − 1 ≤ 2a. Multiplying by the previously enclosed derivative gives the added column errors. The time derivative is f on that tube.

## Existence and least period

Angular momentum conservation gives

```math
 3L=(2r-s)\times u+(2s-r)\times w=0.
```

The test omits one terminal velocity component whose coefficient excludes zero on the terminal tube. If the other three vanish, all four vanish. Zero total momentum gives physical rest for all bodies. Write G for the three retained residuals. For the dyadic matrix C chosen by numerical inversion the program encloses the row-sum norm q of I − C DG on the three-dimensional cube of radius ρ about c and the defect d = ‖CG(c)‖∞. The strict test q + d/ρ < 1 proves that the Newton map x − CG(x) is a contraction into the cube. Since q < 1 also implies C is invertible, there is exactly one zero in the cube. The inverse is merely a proposal. Its accuracy is never assumed.

The initial condition is invariant under combined time reversal R and signed exchange S, where S is the half-turn followed by swapping bodies one and two. At rest, R fixes the state. If τ denotes the verified stopping time, time reversal gives the state Sx₀ at 2τ and x₀ at 4τ. Collision exclusion over the first quarter extends by the same symmetries. Before any tube permits simultaneous rest, at least one velocity component excludes zero. From the first ambiguous tube through the terminal tube the derivative of the dilatation is required to be strictly negative. For D = ∑qᵢ·vᵢ it equals

```math
 D'=(\|u\|^2+\|w\|^2+\|u-w\|^2)/3
      -1/\|r\|-1/\|s\|-1/\|r-s\|.
```

Since D = 0 at the proved stop, there is no earlier stop in (0,τ). A strictly smaller least labelled period would be at most 2τ and time reversal would force an additional rest half that period before τ. Time zero itself is not a rest. Therefore 4τ is the least labelled period.

## Linear instability

Let U denote the enclosed derivative at the actual quarter time with that time fixed. The kinetic metric in the relative coordinates is M = [[2I,−I],[−I,2I]]/3. With Ω = [[0,M],[−M,0]], the symplectic identity gives U⁻¹ = Ω⁻¹UᵀΩ. The implementation also checks interval consistency of U⁻¹U with the identity. Reversibility gives R U⁻¹ R U for the derivative over the first half-period. The second half follows by conjugation with S. The full monodromy is

```math
 P=(S R U^{-1} R U)^2.
```

If the modulus of the trace of P or P² exceeds eight, at least one multiplier has modulus greater than one. The test reports linear instability only when an interval proves such a strict inequality. Otherwise the classification is unresolved.

---

Plato machine (by Konstantin Maltsev) · AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2

## Adaptive square coverage

When a single square is too wide, [cover.py](cover.py) partitions it into four closed children, down to a specified maximum depth. A leaf is excluded only after a uniform flow calculation succeeds. The sibling boundaries overlap but have zero area. If any leaf remains unresolved, the result is a partial cover.

From the repository root run

```sh
python verification/arb_euler/cover.py 0.347111 0.532728 --radius-bits 12 --through 16 --depth 4 -o example.json
python verification/arb_euler/cover.py --inspect atlas/controls/cover.json
```

The [stored calculation](../../atlas/controls/cover.json) covers a square with half-width 2⁻¹². The single-square test was inconclusive. Its four children all passed, excluding simultaneous rest from time zero through the quarter-period horizon for T⋆ ≤ 16. The total area is 1/4,194,304 in velocity coordinates. A separate [narrower square](../../atlas/controls/long-cell.json) reaches T⋆ ≤ 120. The two results have different time horizons. Neither says that all periodic three-body solutions have been classified on these regions.

Inspection uses rational arithmetic to check the subdivision, source bounds, elapsed-time inequality and covered area. It assumes the stored enclosures. Re-run the first command to evaluate the differential equations again.
