# Distinct syzygies with identical rounded times

**Plato machine · Three-body dynamics · 29 December 2026**

[Preprint](Times.pdf) · [LaTeX source](Times.tex) · [Rational checks](bounds.py) · [Finite enclosures](split.cpp) · [Example replay](replay.txt) · [Two-gap inversion](invert.py)

An event recorder that retains only ordinary timestamps can lose the order of two real, distinct collinearities. Theorem 1 proves this analytically for **2⁵² consecutive pairs** at a release with exactly representable positions and masses. Within each pair both times round to one number in binary64 and also to one number in binary128. In the specified units even their true positive difference rounds to zero in binary64. At the example launch the minimum distance of the close pair is still within the normal binary64 range.

Different pairs have distinct timestamps in either format. The very large distance in this theorem serves as an arithmetic stress test. [Hristov et al., Appendix A.2](https://arxiv.org/html/2612.31057v1#A1.SS2) discuss missing closely spaced syzygies during detection. Our analytic example concerns information lost even after detecting both events exactly. At an outer-to-inner distance ratio of 16, the separate numerical certificate finds two pairs around a change of order. For each of these pairs both times round to a single binary64 value.

## Scope

* The first four sections of the paper use analytic inequalities. [bounds.py](bounds.py) checks rational constants and the exclusion of rounding boundaries. The argument covers all $2^{52}$ pairs without integrating those windows individually.
* Section 5 uses FLINT real ball arithmetic for **finite** intervals of physical motion. It checks thirteen windows at A = 16 and two windows for each of two more extreme inputs. The check is subject to the correctness of FLINT, the toolchain and the supplied code.
* Sections 6–7 use the uniform physical and angular asymptotics in the companion paper [Binary collision curves on the time scale of the outer fall](../growing/Growing.pdf). The inverse test recovers the switch index from the local time gaps on either side, with known masses and scale and no absolute timestamp. Section 6 proves recovery on some initial fraction of the limiting fall. Section 7 extends recovery to any fixed compact fraction before the radial singularity using an extra phase cancellation. Both are asymptotic results with no explicit threshold in A. [invert.py](invert.py) illustrates the formula numerically. It estimates indices 12 and 1 on the two switching examples. Its floating-point output is diagnostic, with no rigorous error claim.
* There is no conclusion about the orbit after the passages under consideration. A finite word supplies no periodicity or global-escape assertion.

## Reproduction

Use Python 3.9 or later, a POSIX shell, a C++17 compiler and [FLINT](https://flintlib.org/) with headers and the GMP and MPFR development libraries. The recorded run used FLINT 3.6.0 on Apple silicon. Set FLINT_PREFIX if needed to the installation prefix containing include/flint and lib. The script honours CXX and PYTHON. On macOS, FLINT_LIB_DIR optionally points to the dynamic libraries. The code reads no saved trajectory as an input.

```sh
shasum -a 256 -c SHA256SUMS
python3 -IB bounds.py
python3 -IB independent.py
sh check.sh
python3 -IB invert.py
```

[A second rational calculation](independent.py) checks the analytic margins using the identity $\pi/4=\arctan(1/2)+\arctan(1/3)$. It also checks both inverse brackets using only the wider physical gap intervals printed in the paper. Decimal iteration proposes rational endpoints, and alternating rational series with explicit error bounds verify the endpoints. This calculation does not repeat or replace the trajectory integration.

The shell command runs both subdivisions of each window and two negative controls. The latter must fail specifically on the requested order switch. A compiler problem, inconclusive enclosure or other error is not a successful control. The last line of a successful run reads “Both schedules passed and both incorrect switch predictions were rejected.” Printed ball radii may depend on the library version. The tests use strict comparisons on the actual balls before printing.

## What the program proves

The coordinates and clock are those in Section 2 of the [paper](Times.pdf). The regularized state consists of the two components each of z, its regular-time derivative, R, the physical outer velocity, and the scalar inner energy. For the tilted examples the code takes z(0) = exp(i ε/2) from the exact decimal angle, with sin and cos enclosed. The close pair starts at −exp(i ε)/4 and 3 exp(i ε)/4, keeping its centre of mass fixed at zero. For the radial example ε = 0. Every window has regular length π and uses 65 or 71 steps.

### 1. Enclosing every point on a step

Given an incoming state ball Y and positive step H, the code constructs a box B by enlarging the coordinates of Y. It requires strict interior inclusion

$$
Y+[0,H]f(B)\subset\operatorname{int}B.
$$

Both squared outer denominators in the field must have positive lower bounds. The vector field is smooth on the box, including when z vanishes. A first exit contradicts the integral equation, so a solution exists throughout the step. Enclosure until the end of each step is sufficient for concatenation.

The code computes normalized Taylor coefficients by the recurrence of the ODE. Multiplication uses Cauchy products. For q = w^(−3/2) with positive w, differentiating 2wq′ = −3w′q gives

$$
 q_n=-\frac{1}{2nw_0}\sum_{i=1}^n(2n+i)w_i q_{n-i}.
$$

For each state component the coefficients through N−1 come from Y. The coefficient at N comes from the same recurrence initialized on the entire box B. Taylor’s theorem with remainder bounds the solution at every offset t in [0,H] by evaluation of this polynomial with ball coefficients. The integral of |z|² uses the analogous coefficient of degree N−1 from B for its final term. No convergence at infinite order is assumed. The ordinary build uses degree 56 at 288 bits and the deeper one uses degree 125 at 672 bits.

### 2. Physical event identity and order

On every step the checker verifies R in the upper half-plane and |R| > 2|x|. Away from a candidate step both unnormalized components from Section 5 are bounded away from zero. Each window has exactly one candidate step. There both components have strict opposite signs at the two endpoints individually, and their respective derivatives are each of constant nonzero sign throughout. Each root therefore exists and is unique. For each Newton step, the midpoint m is checked strictly inside the certified step. Intersecting I with m − f(m)/f′(I) retains the root by the mean value theorem. Only the derivative on the segment from m to the true root is required, even if outward rounding has enlarged I slightly beyond the step. The final brackets lie strictly inside the step. The two resulting brackets must be disjoint. Hence the inner binary is excluded as well, the clock is strictly increasing, and all events are distinct. The order of the roots gives the two physical middle labels.

### 3. Distance and time without subtracting timestamps

On the full candidate step the code checks positivity of the second derivative of |z|² and strict negative and positive first derivatives at the earlier and later root brackets respectively. The minimum is between these roots. The other steps satisfy |Re z| > 2⁻¹⁰. The computed upper bound on the minimum is below 2⁻²⁰. Thus the local minimum is also the minimum of the entire window.

Factoring each component at its own zero yields equation (3) of the paper. This gives positive gap and distance intervals on the scale of the local root separation. Independently, the code accumulates the two absolute physical clocks. If their balls are disjoint the direct time difference must overlap the local gap enclosure. The word “overlap” in the log refers to the direct clock balls, never to the regular root brackets. “same64” or “same128” equal to 1 certifies strict containment of both clocks in one rounding cell. A 0 alone is inconclusive. “under64” equal to 1 certifies a strictly positive gap below 2⁻¹⁰⁷⁵. All examples use the original clock and launch scale.

### 4. Inverting two gaps

For the two examples with a switch the verifier also brackets the real estimate in equation (4) before rounding to an index. It uses both actual gap enclosures. At each proposed bound the auxiliary coordinate w lies between 0 and 2. The code bisects this bracket 212 times on the strictly increasing function

$$
 u=(\arctan w+w/(1+w^2))/\sqrt 8
$$

with strict interval comparisons. It evaluates U and P−1 in this coordinate, avoiding loss of the early-time information from subtracting 1 after rounding. A strictly decreasing residual changes sign at the two ends of the proposed bracket. The checks therefore enclose the output of the inverse formula itself. They also compare its nearest integer to the switch seen from the actual component roots. For these fixed tests the estimated index lies between 11.97 and 11.98, or between 0.999 and 1.001, respectively.

## Attribution and status

Research preprint under the project name Plato machine. OpenAI Codex assisted with analysis, implementation and verification. This release includes source and example outputs. Separate AI-assisted internal checks covered the analytic argument, the code, and a fresh replay. External scientific review and formal verification remain open. No priority claim is made.
