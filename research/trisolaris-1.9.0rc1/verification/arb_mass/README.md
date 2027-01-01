# Rest-to-rest verification for positive masses

Given an approximate release triangle and a full period, this program encloses a periodic solution of the planar Newtonian three-body equations. A successful inclusion gives a collision-free orbit and its **least period for the labelled bodies**. An optional parameter box gives one such solution for every mass triple in that box. The linear test acts on the four-dimensional symplectic quotient after removing translations and the two neutral directions and their conjugates.

The [worked examples](examples/README.md) include numerical solutions previously reported by Guéorgui Maissouradze and controls from the [rest-triangle solver](../../docs/rest.md). The reported neighbourhoods are very small. Their widths are explicit lower bounds on the range proved here. They say little about the size of an actual stability region.

## Try a known solution

From this directory, Python 3.10 or later suffices to check the stored arithmetic.

```sh
python audit.py S2 S3
python tests.py
```

These commands take the saved differential-equation bounds as inputs. To recompute those bounds, build the C++17 worker against FLINT 3 with Arb, GMP and MPFR development files. The reference build used FLINT 3.6.0. If needed, set `FLINT_PREFIX` to the prefix containing `include/flint` and `lib` and configure the runtime library search path. The build also supports `pkg-config`.

```sh
bash build.sh
./build/model_test
python audit.py --integrate S2
python prove.py examples/inputs/S2.json --profile medium --iterations 0 \
    --radius-bits 95 --mass-bits 137 -o S2-new.json
```

The native regression checks the relative accelerations, spatial derivatives, Taylor coefficients and dilation rate against a Cartesian three-body control with exact pairwise distances. It covers unit masses and all six permutations of (2,3,5).

Run `python audit.py --integrate --save fresh` for every stored proof and new receipts in a fresh directory. This can take many minutes. A new run may differ across builds. The audit verifies that the new posterior enclosure fits strictly inside the original uniqueness cube at every mass, with the same mass domain and spectral conclusions. For exact reproduction on the same build, `python prove.py examples/inputs/S2.json --replay examples/proofs/S2.json` also requires the same executable digest and identical output. Replace `--replay` with `--inspect` for the stored algebra only.

## Supply another release

The physical initial conditions are

```math
q_1=(-1/2,0),\qquad q_2=(1/2,0),\qquad q_3=(x,y),\qquad
\dot q_1=\dot q_2=\dot q_3=0,\qquad G=1.
```

Use a JSON object with `x`, `y`, full period `T` and a three-element array `masses` in body order. An optional `G` must be one. A [sample input](examples/inputs/target.json) gives the exact format. Decimal strings preserve digits in other software. The parser also reads JSON number tokens as decimals. The input guard requires each mass, the full period and y to exceed 10⁻⁴⁰. Start with an accurate candidate. An optional zero to four numerical Newton steps choose a centre. Every interval calculation starts again from that centre. The input decimals themselves need not solve the equations.

- `--profile` selects working precision, state order, variational order and mesh factor in [prove.py](prove.py).
- `--radius-bits r` sets the half-width ρ = 2⁻ʳ for **each** of x, y and half-period τ. Each variable can vary independently.
- `--mass-bits b` with b > 0 extends each exact decimal mass independently by ±2⁻ᵇ. The default b = 0 keeps the masses fixed.
- `--iterations` defaults to two. A failure of the numerical correction, enclosure or spectral consistency checks is inconclusive. The CLI refuses to overwrite a receipt.

The receipt contains the exact input digest, ordered masses, working parameters, executable digest, native dyadic enclosures and rational checks. The parameters are precision, state order, variational order, radius exponent, mesh factor, numerical correction count and mass exponent. Each native scalar has four hexadecimal integers encoding its midpoint and radius as mantissa times two to an exponent. In `arithmetic`, intervals use pairs of rational endpoint strings. `root_box` gives the uniqueness cube and `posterior_radius` gives a potentially sharper error bound from its centre. The full period equals 2τ. The quantity T* = T |E|³ᐟ² removes length scaling at fixed masses. It changes under mass scaling.

## What is checked

### Enclosing a family

Write a, b, c for the ordered masses, r = q₁ − q₃, s = q₂ − q₃, q = (r,s) and v = q′. Removing translations is exact since the centre of mass stays at rest. With F(d) = d / ‖d‖³, the acceleration pair is

```math
r''=-(a+c)F(r)-bF(s)-bF(r-s),\qquad
s''=-aF(r)-(b+c)F(s)+aF(r-s).
```

The [kernel](kernel.cpp) uses the [shared flow bounds](../arb_euler/README.md#proof-of-the-flow-bounds) with these coefficients in the field, Taylor recurrence and spatial Jacobian. All masses are enclosed **before** the rigorous flow starts. For each fixed admissible mass, the centre defect contains the difference between the flow at the dyadic midpoint and the next midpoint. The derivative enclosure covers the segment from that midpoint to every admissible state. Both bounds use the entire mass box. Thus the recurrence for the state offset, Δₙ₊₁ ∈ Jₙ Δₙ + dₙ, propagates the effects of varying the masses as well as the Taylor remainders and rounding. No mass derivative or interpolation is assumed. The four initial relative coordinates each receive an independent radius ρ, which contains the correlated launch variations. A final two-sided tube accounts for the uncertainty in τ.

Let K denote the kinetic metric and J the rotation through π/2 applied to each planar vector.

```math
K=\frac{1}{a+b+c}
\begin{pmatrix}a(b+c)&-ab\\-ab&b(a+c)\end{pmatrix}\otimes I_2,
\qquad L=(JKq)^\top v.
```

Conservation of L = 0 lets the program omit one component of terminal velocity whose coefficient in JKq stays away from zero. Call the other three components f. If U denotes the derivative of the fixed-time half flow, the first two columns of Df are the corresponding velocity rows of −U₁ − U₃ and −U₂ − U₄, numbering columns from one. The last column is the corresponding terminal acceleration. With C a point preconditioner and p the centre, require

```math
\delta=\sup\|I-C Df\|_\infty,\qquad
\epsilon=\sup\|C f(p)\|_\infty,\qquad
\delta+\epsilon/\rho<1.
```

The suprema range over all admissible masses and, for the derivative, the entire shooting cube. The code computes upper bounds. The first inequality δ < 1 implies C and Df are nonsingular. For every fixed mass triple the map z ↦ z − C f(z) is a contraction taking the closed cube strictly inside itself. Its unique root is within ε/(1−δ) of p. The remaining velocity vanishes by the angular momentum identity. The implicit function theorem gives local analytic dependence on the masses. Uniqueness joins these local solutions on the box. This allows the release shape and the period to change with the masses.

### Least period

Every tube excludes collisions. For D = Σ mᵢ (qᵢ − q_CM) · vᵢ the worker encloses

```math
D'=\sum_{i<j}m_i m_j\left(\frac{\|v_i-v_j\|^2}{a+b+c}
-\frac{1}{\|q_i-q_j\|}\right).
```

D vanishes at a simultaneous rest. Strict negativity of D′ on the first tube isolates the launch. Subsequent tubes exclude simultaneous rest by velocity or belong to a final overlapping sequence with D′ strictly negative all the way through the terminal time tube. There can be only one zero of D in this sequence. The enclosed return supplies it. Reversibility gives a period 2τ. Any smaller positive period P would give another rest at P/2 by reflection about the launch, contradicting the exclusion. This argument preserves the labels.

### Linear spectrum and finite resonance test

At the two brakes the reversor R = diag(I₄,−I₄) fixes the state. The fixed-time derivative of the full period is P = R U⁻¹ R U. In relative positions and velocities,

```math
\Omega=\begin{pmatrix}0&K\\-K&0\end{pmatrix},
\qquad U^{-1}=\Omega^{-1}U^\top\Omega,\qquad
K^{-1}=\begin{pmatrix}1/a+1/c&1/c\\1/c&1/b+1/c\end{pmatrix}\otimes I_2.
```

The autonomous flow and rotations give fixed vectors (0,q″) and (Jq,0) at the initial brake. They are independent since q ≠ 0 and D′ < 0 there. The two Hamiltonians commute by rotational invariance, so these vectors span an isotropic plane V. The symplectic map P fixes V pointwise and induces the identity on the dual quotient by V^Ω. Its action on V^Ω/V is four-dimensional and symplectic. Hence

```math
\det(\lambda I-P)=(\lambda-1)^4
(\lambda^2-z_1\lambda+1)(\lambda^2-z_2\lambda+1).
```

The kernel computes σ = tr(P) − 4 = z₁ + z₂ and Δ = 2 tr(P²) − σ² = (z₁ − z₂)². A separate [rational interval calculation](rational.py) recomposes the return from the four blocks of U, sums all 28 principal minors of size two into e₂, and uses z₁ z₂ = e₂ − 8 − 4σ. It checks consistency of the traces, discriminants and conclusions. It also checks the inverse identity, force at the final brake, energy, transport of the two symmetry directions, the Newtonian scaling identity U(q₀,0) = (q₁,−3τ q₁″/2) for the two brake configurations, and the differentials of energy and angular momentum. These rational checks share the native flow enclosure. They cannot validate a fabricated trajectory or replace re-integration.

### Reducing cancellation

The full trace tests can lose precision to cancellation, as in S6. The rational calculation also works directly on the quotient. At each brake write g = q″ and d = Jq. They are K-orthogonal by rotational invariance. With both vectors nonzero, the common K-orthogonal complement W is a plane. The tangent space at fixed energy and angular momentum satisfies gᵀK δq = 0 and dᵀK δv = 0. Taking the quotient by (d,0) and (0,g) leaves a unique representative in W × W. This construction respects the sign change of velocities under R.

Select a nonsingular two-column minor in the constraints for W and construct a 4 × 2 basis E by solving for those two coordinates. Let F = E (Eᵀ K E)⁻¹. The canonical lift and projection are

```math
(x,p)\mapsto (E x,F p),\qquad
(\delta q,\delta v)\mapsto(F^\top K\delta q,E^\top K\delta v).
```

Indeed Eᵀ K F = I and both projection blocks annihilate the removed directions. Lifting at launch, applying U and projecting at the second brake gives a symplectic half map with blocks A, B, C, D. The rational verifier checks the symplectic identities, bounding the basis and all operations over the full parameter domain. Directed rounding of intermediate fractions to a dyadic grid of spacing 2⁻²⁵⁶ only enlarges the intervals.

Applying the reversibility formula on this quotient, the reduced return Pᵣ satisfies

```math
P_r+P_r^{-1}=\mathrm{diag}(Z,Z^\top),\qquad
Z=4D^\top A-2I=4B^\top C+2I.
```

This follows by multiplying the blocks and using Dᵀ A − Bᵀ C = I. The eigenvalues of Z are exactly z₁ and z₂, since each reciprocal pair gives its sum twice for Pᵣ + Pᵣ⁻¹. Two evaluations enclose σ = tr(Z) and π = det(Z) via

```math
\pi = 16\det(D)\det(A)-2\sigma-4
     = 16\det(B)\det(C)+2\sigma-4.
```

The checks use the intersection of the two coefficient enclosures with the full rational result. The receipt lists the conclusions from the native trace, the full rational polynomial and each factored polynomial individually. An inconclusive full test can coexist with a decisive reduced test. Any contradictory decisive classifications or disjoint coefficient bounds abort the calculation. These identities provide different algebraic checks on the same U.


### Interpretation

If Δ > 0 and both indices are strictly between −2 and 2, the four reduced multipliers are simple, distinct and on the unit circle. This gives bounded linear iterates on the quotient. A negative discriminant or an index strictly outside [−2,2] implies a multiplier outside the unit circle. Boundary or insufficiently separated cases can be unresolved.

For simple elliptic returns put zᵢ = 2 cos θᵢ. The recurrence c₀ = 2, c₁ = z, cₙ₊₁ = z cₙ − cₙ₋₁ encloses 2 cos(nθ). For single-frequency resonances the verifier tests the exact real roots of cₙ(z) − 2. These sets are {2}, {2,−2}, {2,−1} and {2,−2,0} for n = 1,2,3,4, respectively. This avoids loss from a repeated root near −1. Disjoint cᵢ(z₁) and cⱼ(z₂) for i,j > 0 and i + j ≤ 4 exclude both signs of mixed resonances. The recorded order is the largest prefix verified for all masses in the box. This linear verifier does not test twist or spatial perturbations. The [separate nonlinear calculation](../normal_form/README.md) uses a tighter root enclosure for S2. The results concern local solutions and carry no completeness or priority claim.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) by Astra 6.2 / Astra 6.3 / Sol 6.2
