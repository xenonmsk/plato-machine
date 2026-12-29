# The optional Taylor–Lagrange flow checker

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
