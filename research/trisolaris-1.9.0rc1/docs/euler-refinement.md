# Symmetric Euler solutions and linear stability

This optional numerical workflow starts from an approximate **symmetric** Euler orbit. It is intended for the physical setting of [Hristov et al. (2025)](references.md#origin-of-the-seed). It refines the two initial velocity components and a quarter-period, recovers the normalized free-fall triangle, and optionally estimates the four nontrivial planar multipliers. A result has numerical status only. It does not supersede [interval verification](inclusion.md).

## Running the calculation

Use Python with NumPy, SciPy and mpmath, GMP with C++ support, and a C++17 compiler. See [build prerequisites](../verification/README.md#3-integrate-the-same-row-from-scratch). From the source root run

```sh
python -m pip install mpmath
bash verification/build.sh --euler-only
python verification/euler.py examples/seeds.jsonl --row 1 --digits 100 --stability-digits 30 -o orbit.json
```

The input uses vx, vy and **the full Euler period T**. Positive velocities, equal unit masses and negative energy are required. The optional T_star or Ts field must agree with the input. CSV selection is by data row. JSONL selection is by physical line. Preserve all input digits. For a lower-cost test, use `--digits 35 --stability-digits 12`. To check the variational matrix by a second, full-period integration add `--full-matrix`. This test is substantially more expensive. Failure means that the requested precision or consistency test was not attained.

For a single input, `--workers 3` can overlap the post-correction Cartesian return with the first two tangent integrations. Only the native subprocesses run concurrently. The mpmath linear algebra stays on one thread. Additional precision levels still require the previous convergence test. The default is one worker. Keep that setting when parallelizing a batch by independent orbits.

## What is checked

The initial positions are (−1,0), (1,0), (0,0). With v = (vx,vy), the velocities are v, v and −2v. The Newton equations set six velocity components to zero at a quarter-period. Two tangent columns come from variations of v and the time column is the endpoint acceleration. QR least squares selects the correction.

A short initial pass is followed by two higher-precision runs using different Taylor orders, arithmetic grids and step factors. Both the residual and the correction must be small. The printed Euler parameters and the free-fall parameters must round identically at the requested number of significant digits. The integrator samples collinearities by orientation changes. At a crossing the middle body is estimated from the longest side. The two flights must give the same sampled word. Missed or unresolved crossings are possible.

A separate [Cartesian solver](precision.md) integrates the full period from the refined parameters. It checks the labelled return and both stops. It probes a finite list of possible repetitions. These diagnostics cannot prove absence of collisions or minimality of the period. Agreement of printed digits is a numerical reproducibility test. It is not a guarantee of correct rounding.

## Variational calculation

The state consists of the first two planar positions and the first two planar velocities. The third position and velocity cancel their sums. The tangent equations use the same pairwise force field with the derivative

```math
K(r) = |r|^{-3}I - 3|r|^{-5}rr^T.
```

The Taylor coefficients of K can be shared across eight tangent directions. With the centre of mass fixed, the symplectic form has upper-right block G = [[2I,I],[I,2I]] and lower-left block −G. Its numerical preservation is checked at the end of the quarter-period.

Let A be the derivative at **fixed** time T/4. Write R for ordinary velocity reversal and S for the reversing symmetry at the Euler state, which exchanges the first two bodies and negates positions. In this frame RS is a spatial half-turn followed by that exchange. The quarter-period endpoint is fixed by R. Reversibility gives the half-period derivative R A⁻¹ R A. The second half is the image of the first under RS. Hence the monodromy matrix is

```math
M=(S A^{-1} R A)^2.
```

With the centre-of-mass modes removed, the energy, rotation and associated symmetries leave four neutral multipliers. For the remaining reciprocal pairs write x = λ + 1/λ and y = μ + 1/μ. Then x+y = tr M − 4 and x²+y² = tr(M²). The solver checks the resulting third-power trace and requires agreement of the unordered multipliers under increased precision. Near coalescing or parabolic multipliers it can be inconclusive. The reported log spectral radius is per period. Divide by the physical period to express a rate per unit physical time in the selected frame.

A local numerical stability classification is separate from nonlinear stability. The interval certificates for the brake solutions do not certify this spectrum.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
