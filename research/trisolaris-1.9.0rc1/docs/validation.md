# From a shooting solution to an interval enclosure

## Claim and equivalence

The catalogue gives 100 separate local existence calculations for planar, collision-free periodic solutions with equal masses and simultaneous rest. The underlying equations use unit gravitational constant and unit masses. Positions and velocities have two real components per body. The centre of mass and total momentum vanish in the shooting frame.

Translations, orthogonal transformations, relabelling, time shifts, time reversal and Kepler rescaling preserve a class. The calculation isolates a solution in a specified section, branch, scale and neighbourhood. It does not address global uniqueness.

## The finite problem

At a collinearity set the local positions to $a,b,-a-b$ on the real axis with $a<-a-b<b$. Write the velocities of the first two bodies as $u+iv$ and $x+iw$ in this frame. Conservation of angular momentum and the fixed energy $E$ give

```math
w=-\frac{(2a+b)v}{a+2b},\qquad
U=\frac{1}{b-a}+\frac{1}{-2a-b}+\frac{1}{a+2b},
```

```math
x=\frac{\sqrt{4(E+U)-3u^2-4(v^2+w^2+vw)}-u}{2}.
```

The third velocity balances their sum. Each node supplies two positive durations. The left flight starts at this state. For the right flight the first two positions become $-b,-a$ and the first two velocities become $x+iw,u+iv$. This combines time reversal, a half-turn and a permutation.

For $e=q_2-q_1$ the shape coordinate is $z=-3(q_1+q_2)/(2e)$. Each endpoint must have zero dilatation $\sum_i q_i\cdot v_i$. The chart velocities vanish at the two outer endpoints. At an interior joint, the complex shapes agree and the shape velocities sum to zero. These are $6m$ real conditions on $6m$ real variables.

Why does shape matching suffice? At zero dilatation and angular momentum the radial and rotational velocity components vanish. Shape and its derivative determine the state up to orientation and scale. For fixed shape and shape velocity, energy at scale $s>0$ has the form $As^2-B/s$ with $A\ge0$ and $B>0$. It increases strictly, so matching the fixed energy fixes the scale. A vanishing chart velocity at such an endpoint implies full rest.

## Enclosing the flow

The [native kernels](../verification/native) use scaled Taylor series on each step, with the step duration fixed when taking the four initial-state derivatives. The fifth column comes from the vector field at the endpoint. An uncertain flight duration enters the final step. Step selection is a numerical heuristic. Each accepted step has a separate enclosure test.

For a difference vector $X$, put $A=X\cdot X$ and $B=A^{-3/2}$. The identity $2AB'=-3A'B$ yields the coefficient recurrence

```math
B_k=-A_0^{-1}\sum_{j=1}^k\left(1+\frac{j}{2k}\right) A_jB_{k-j}.
```

The [tail calculation](../verification/native/tail.hpp) works with absolute coefficient sums on the unit time disk. A pair $(a,b)$ bounds the scalar sum and the maximum, over derivative columns, of their respective sums. Products use $(a,b)(c,d)=(ac,ad+bc)$. Let $H(P,Q)$ sum products of known coefficients of combined degree at least $N$. Below, plain capitals denote absolute sums through order $N-1$, and subscripts t denote tails starting at order $N$.

Given a common position bound $Q$ from order $N+2$, the linear coordinate differences have tails bounded by $|X_N|+|X_{N+1}|+3Q$. Sum over both components to bound the tail of the squared distance. The two required majorants are

```math
A_t\ \ge\ \sum_{u=1}^2\left[ H(X_u,X_u)+X_{u,t}(2X_u+X_{u,t})\right],
```

```math
B_t\ \ge\ \tfrac32 |A_0^{-1}|\left[H(A,B)+A_+B_t+A_t(B+B_t)\right],
```

where $A_+$ excludes the constant term. The tail of each force component is bounded by $H(B,X_u)+X_{u,t}B+B_t(X_u+X_{u,t})$. Sum the forces acting on each body and take the componentwise maximum $F_t$. For step magnitude $h$, the velocity tail from order $N+1$ is bounded by $V=hF_t/(N+1)$. The position bound must satisfy $Q\ge hV/(N+2)$.

These inequalities bound finite sums by induction. At index $k$, position coefficients through $k$ are available, and the recurrence only uses earlier inverse-power coefficients. This gives successive bounds on $B$, the force, velocity through $k+1$ and position through $k+2$. Passing to the limit gives absolute convergence. The algorithm accepts a majorant only after all inequalities hold simultaneously.

## Contraction, period and distinctness

For a shooting residual $F$, centre $c$, radius $R$ and derivative interval $J$, the solver chooses a numerical approximation to an inverse and converts it to a dyadic matrix $C$. [Integer arithmetic](../verification/contraction.py) checks upper bounds $\delta$ for $\lVert I-CJ\rVert_\infty$ and $\epsilon$ for $\lVert CF(c)\rVert_\infty$. The strict inequality $\epsilon+\delta R<R$ proves contraction into the box. It also gives $\delta<1$, invertibility of $C$ and an error at most $\epsilon/(1-\delta)$.

The coordinate enclosures must exclude every collision. Within the open half-period, at least one velocity component must exclude zero. The exception is a terminal segment of an outer flight. There the derivative of the dilatation must be strictly negative through the endpoint. Since the endpoint dilatation is zero, this excludes earlier rest on that segment.

Reflection in time about the second brake returns every label to its initial position. Any smaller period P would imply a rest at P/2 by time reversal, contradicting the open-interval test. Comparing scale-invariant least periods separates all 4,950 pairs. The minimum interval gap exceeds 14.54546. When the two brake shapes are indistinguishable by their side intervals, inclusion of the reversed posterior box in the original uniqueness box tests congruence.

A syzygy is a collinearity, labelled by the middle body. The area, its derivative and the endpoint signs determine the crossing count. The common primitive block `1231221321` describes the symbolic sequence. Its length cannot establish a physical period.

## Higher precision

Let $x_*$ be the enclosed zero, $c$ an evaluation centre, $d$ a correction and $y=c+d$. If $A$ is the average Jacobian along the segment from $c$ to $x_*$, the error $e=x_*-y$ satisfies

```math
e=(I-CA)e-C(F(c)+Ad).
```

This bounds corrections without assuming the numerical linear solver is exact. The first two refinements use the original derivative enclosure with 280-bit point grids. The last uses a derivative enclosure around the second posterior and evaluates the residual on a 392-bit grid. For a coordinate function $g$ with average derivative $G$ along that same segment, $g(x_*)=g(c)+Gd+Ge$. Both brake shapes are reconstructed using these intervals. The catalogue checker verifies rounding at the stated precision and all coarser resolutions.

The flow calculations share the physical reduction and Taylor recurrence. Repeating a calculation cannot rule out a shared derivation error. Review by an independent implementation remains important.

## Scope of the comparison

The 200 normalized brake phases were compared with 29,472 printed starts from the [three comparison tables](references.md#comparison-data). Across 5,894,400 comparisons, the minimum maximum-norm gap in the two sorted short sides exceeded 0.0000290389. The smallest new T* exceeds the largest tabulated value by more than 10.94. These are distances to the numbers as printed. The comparison provides no proof that every exact solution in earlier searches has been classified, or that no other catalogue contains an entry.

The cubic predictor acts on a central graph. Mixed transverse terms can include resonant cubic monomials. The validation makes no fourth-order remainder assumption in the full four-dimensional return map. It imposes the physical equations at every node.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
