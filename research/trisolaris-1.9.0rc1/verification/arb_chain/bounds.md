# Relative-coordinate enclosures and the return derivative

This note describes the [scaled flow](series.hpp). The [Arb Taylor–Lagrange route](../arb_euler/README.md#proof-of-the-flow-bounds) uses a different local remainder calculation. Both work in the centre-of-mass frame with three unit masses and G = 1. The interval interfaces use [FLINT real balls](https://flintlib.org/doc/arb/index.html) and [matrices](https://flintlib.org/doc/arb_mat/index.html). For the arithmetic model see [Johansson, 2017](https://arxiv.org/abs/1611.02831).

## Time and length scales

Write r = q₁ − q₃, s = q₂ − q₃ and D = (r, s, r − s). For F(z) = z/‖z‖³, the equation for Dᵢ is the sum of Aᵢⱼ F(Dⱼ), with rows (−2,−1,−1), (−1,−2,1), (−1,1,−2). The last equation follows by subtraction. On a proposed step h, use unit time τ = t/h and Yᵢ = Dᵢ/Lᵢ. Each positive Lᵢ is a power of two near the corresponding pair distance. The coefficient of F(Yⱼ) is Aᵢⱼ h²/(Lᵢ Lⱼ²). In the physical position Jacobian with velocity scaled by h, the Hessian of each pair potential instead carries the factor h²/Lⱼ³. Choosing h and Lᵢ is heuristic. A separate [Picard tube](../arb_euler/flow.hpp) encloses all real intermediate times and bounds the separation from zero.

## Absolute tails

Use the sum of absolute Taylor coefficients on the closed unit disk. At cutoff n, let a and b be polynomial heads of degree below n, and let A and B bound their respective tails beginning at n. Write H(a,b) for the sum of |aᵢ|·|bⱼ| over head indices with i+j ≥ n. The omitted product is bounded by

    H(a,b) + ‖a‖ B + A (‖b‖ + B).

This formula applies componentwise. The two position coefficients at n and n+1 are computed explicitly. Start with a trial uniform bound Q on position tails from n+2. For each component x of Y, the tail from n is at most |xₙ| + |xₙ₊₁| + Q. Applying the product bound twice gives an omitted bound Dₜ for d = x² + y². Write d₊ for its head without the constant term.

For b = d^(−p/2), p = 3 or 5, the identity 2d b′ + p d′b = 0 gives

    bₖ = −(1/d₀) ∑ᵢ₌₁…ₖ (1 + (p−2)i/(2k)) dᵢ bₖ₋ᵢ.

Set c = (p/2)|1/d₀| and g = c(‖d₊‖ + Dₜ). With g strictly below one, a bound for the omitted coefficients of b is

    Bₜ = c [H(d,b) + Dₜ ‖b‖] / (1 − g).

Only head norms occur on the right. Applying the product bound to each component of bY for p = 3 and using the scaled coefficients above gives a force tail Fₜ. The velocity and position bounds in unit step time are Fₜ/(n+1) and Fₜ/((n+1)(n+2)). The implementation accepts only when the proposed Q covers every position bound. No convergence assumption is needed in this argument. The bounds hold first for finite partial sums. Given position coefficients through k within the trial budget, the inverse-power recurrence bounds coefficients through k and then the force fixes the position through k+2 within the same budget. The resulting uniform majorant gives absolute convergence. The real solution agrees with the series by local uniqueness on the collision-free tube.

For the variational equation the planar derivative is

    K(Y) = b I − 3 d^(−5/2) Y Yᵀ.

The omitted bound for each matrix component uses the same product inequality. The implementation computes K₂₂ as −b − K₁₁. The variational heads contain the four position rows for all eight initial columns. For each position index j use the maximum over columns of the absolute coefficient at each degree. Let wⱼ bound the terms at n and n+1. For row i of the scaled linear equation write gᵢⱼ for a coefficient head, hᵢⱼ for its tail and uⱼ for the head of the variational position bound. The known force error and the coefficient multiplying the unknown remainder are bounded by

    A = maxᵢ ∑ⱼ [H(gᵢⱼ,uⱼ) + hᵢⱼ ‖uⱼ‖ + (‖gᵢⱼ‖ + hᵢⱼ) wⱼ],
    B = maxᵢ ∑ⱼ (‖gᵢⱼ‖ + hᵢⱼ) / ((n+1)(n+2)).

The scaled velocity tail is at most A/((1−B)(n+1)), and the position tail is smaller by another factor n+2. The code requires B < 1/2. Initial conditions range over the complete interval input of the step. The variational cutoff may differ from the point cutoff.

## Fixed-point arithmetic and floating bounds

The [coefficient type](fixed.hpp) has L words of 64 bits, with P = 64L−27 fractional bits. The top word is signed. Terms of a product from words i and j have shift 64(i+j)−P in output units. For i+j ≤ L−3 a term has size below 2⁻³⁷ output units. A retained term with a negative shift loses less than one unit under signed arithmetic right shift. Adding L² output units per product covers all terms. The modular centre is interpreted as signed only after checking the sum of absolute product bounds. The cutoff 2²³ leaves a factor of eight before the signed limit 2²⁶. Plain additions combine two checked centres. Integer factors are bounded by 1,024 and are checked before multiplication.

For centre magnitudes m and radii r the propagated product error includes m₁r₂ + m₂r₁ + r₁r₂ as well as the product rounding bound. The positive sums use IEEE binary64, round to nearest, gradual underflow, no fast math and no contraction of floating operations. At most 440 products enter a dot sum. Even a chain of 10,000 rounded positive operations has relative error bounded by γ₁₀₀₀₀ = 10,000·2⁻⁵³/(1−10,000·2⁻⁵³) < 1.12·10⁻¹² for normal results. The code expands positive bounds by 1+10⁻¹⁰ and adds 10⁻²⁶⁰. Between expansions a path has fewer than 10,000 operations, and the additive allowance covers the subnormal error of these small sums. In the two divisions by 1−g and 1−B the operands are bounded away from zero by 0.02 and 0.5. The directed margin also covers the corresponding subtraction and division roundoff. Nonfinite intermediates cannot be accepted. These bounds apply only to the compiled widths, positive bounds and degree limits in the source. The differential test exercises all five widths against Arb. Testing supplements the error analysis and does not validate arbitrary compiler transformations.

## From local maps to a closed orbit

At each step the point integration encloses the image of its midpoint. A separate integration encloses the local Jacobian over the propagated input. The affine error column represents the midpoint defect. The mean-value theorem justifies composing the augmented matrices. A binary tree groups consecutive products to reduce interval inflation. Uncertainty in the final duration is enclosed in a terminal tube and a derivative growth bound. The nominal launch is rounded to dyadic coordinates for the native call. The derivative on the enlarged box transports the difference between that centre and the exact fixed-energy launch.

The chart, reversal and node ordering are described in [the shooting equations](../../docs/validation.md#the-finite-problem). The two outer nodes require zero shape velocity. The solver imposes zero dilatation independently on every leg. The supplied period is twice the sum of all durations, so interval uncertainty ρ in each of 2m durations adds at most 4mρ.

Let C be a dyadic approximate inverse of the shooting derivative, J the interval derivative on the full cube of radius R, and F the point residual. With Δ = |I−CJ| and d = |CF|, either of two inequalities suffices.

- Uniform. If ε = ‖d‖∞, δ = ‖Δ‖∞ and ε + δR < R, the posterior radius is ε/(1−δ).
- Weighted. A numerical solve proposes a vector 0 < w < R. Check d + Δw < w componentwise and maxᵢ (Δw)ᵢ/wᵢ < 1 using interval bounds. Use max wᵢ for a uniform posterior. The weighted norm also excludes a second root elsewhere in the full cube because its derivative bound holds throughout that cube.

Both checks give invertibility of C and contraction of the preconditioned fixed-point map. The stored endpoints, steps and norm summaries cannot substitute for the derivative integration.

## Linear instability

All derivatives are fixed-time derivatives, including variation off the fixed-energy surface. In relative position and velocity coordinates the momentum metric is G = [[2I,−I],[−I,2I]]/3. With Ω = [[0,G],[−G,0]] the backward derivative of a physical flow U is Ω⁻¹UᵀΩ. Let V reverse velocities and S exchange and negate the two relative vectors and their velocities. For the two legs L and R at a node, the derivative from its left brake chart to its right chart is R S V L⁻¹. Between nodes apply V and the rotation from the outgoing edge to the incoming edge. These are fixed changes of coordinates along the exact reference trajectory. Differentiating the choice of frame would give a different calculation.

The product K contains m anti-symplectic node factors and m−1 anti-symplectic joint factors. Its inverse is −Ω⁻¹KᵀΩ. In the physical frame the monodromy is conjugate to V K⁻¹ V K. Rotations and label permutations commute with V and cancel from the trace. [The trace test](linear.py) uses the full eight-dimensional matrix and its square. If either trace interval lies strictly outside [−8,8], at least one multiplier has modulus greater than one. An inconclusive trace test does not establish stability. This is a linear test and supplies no KAM claim.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2


## Larger archived systems

For a shooting derivative with more than 512 rows the [banded check](banded.py) uses sparse floating-point LU to propose a matrix C. Every proposed entry is converted to an exact integer over 2⁹⁶. Let B be the matrix of midpoints floored to the 2⁻¹²⁰ grid. The program computes the row norm of I−CB with exact integers on the 2⁻²¹⁶ grid. It adds ‖C‖∞ ‖J−B‖∞ using outward bounds. It bounds the preconditioned residual by ‖C‖∞ ‖F‖∞. The large-system route requires the uniform inequality. No claim depends on the quality of the LU approximation alone.
