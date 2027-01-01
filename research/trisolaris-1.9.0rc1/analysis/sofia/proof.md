# Validated half-twist returns

This note covers the [six sample inclusions](README.md#interval-results). The proof uses the planar Newtonian flow, unit masses and G = 1. The input decimals need only be near the root. The enclosing cube is in (vx, vy, τ), with τ half the physical period.

## Return equations

At launch the two outer bodies are at (−1,0) and (1,0) with velocity (vx,vy). The middle body is at zero with velocity −2(vx,vy). Use r,s for the positions of the two outer bodies relative to the middle one and u,v for their relative velocities. The initial relative velocities both equal 3(vx,vy). The map

```math
R(r,s,u,v)=(-s,-r,v,u)
```

combines time reversal, central inversion and exchange of the outer bodies. As the masses are equal, R reverses the flow. The start is fixed by R. The [flight worker](half.cpp) uses [the shared Arb integration scheme](../../verification/arb_euler/README.md#proof-of-the-flow-bounds) to enclose the flow at τ and its derivative U at **fixed** time, allowing both velocities and τ to vary over the cube. The initial four velocity intervals vary independently with radius 3ρ, covering the physical variations of radius ρ in each input. The final time tube covers ±ρ. The worker requires positive separation on every step and excludes simultaneous rest.

The terminal conditions are r+s = 0 and one component of u−v equal to zero. At s = −r angular momentum is r × (u−v). It vanishes by conservation. Select the velocity component whose corresponding position component in r stays bounded away from zero. Then the omitted velocity equation follows. Consequently the terminal point is fixed by R. Reversibility yields a labelled return at 2τ.

Call the three residuals F. Apply their linear map to columns of U to obtain the two initial velocity derivatives, adding the matching outer velocity columns with factor three. Apply it to the terminal vector field for the τ derivative. Invert the midpoint of the enclosed derivative exactly over the rationals to obtain C. For cube centre a require

```math
\|I-C\,DF\|_\infty + \|C F(a)\|_\infty / \rho < 1.
```

Thus z ↦ z − C F(z) is a contraction taking the closed cube strictly into itself. Its unique fixed point is a zero of F.

## Primitive period

For a smaller positive period P, the least period would be 2τ/n for some integer n ≥ 2. The solution moves and its period group is closed and discrete. Reflection about the origin of time then fixes the state at τ/n under R. This lies in (0,τ/2].

A [separate pass](primitive.cpp) excludes **all** R-fixed points in that interval for the entire launch box. It begins at zero, where r+s = 0. A strict sign for one component of u+v on the first closed tube gives strict monotonicity and excludes an immediate second zero. On every subsequent tube some component of r+s or u−v excludes zero. If no component suffices, the step is halved and retried. The last tube extends beyond half the upper bound for τ. Failure gives no assertion. These two passes share a differential-equation kernel.

## Identifying the two starts

At the second R-fixed point the physical middle body is again at the centre of mass and the physical outer velocity is u/3. Put d = |r|. Translation, rotation, Newtonian scaling, a possible reflection and a possible exchange of outer labels give the normalized launch

```math
\left(\frac{|r\cdot u|}{3\sqrt d},\frac{|r\times u|}{3\sqrt d},\frac{\tau}{d^{3/2}}\right).
```

At the next half period it is again fixed by R. The entire enclosure of this triple for row 6 lies strictly inside the uniqueness cube of row 7. This identifies one motion up to these symmetries and time shift. The other four solutions and this pair have disjoint intervals for their scale-invariant least periods.

## Linear stability

In relative positions and velocities the mass metric and symplectic form are

```math
G=\tfrac13\begin{pmatrix}2&-1\\-1&2\end{pmatrix}\otimes I_2,\qquad
\Omega=\begin{pmatrix}0&G\\-G&0\end{pmatrix}.
```

At a return, compute the full derivative P = R U⁻¹ R U using U⁻¹ = Ω⁻¹ Uᵀ Ω. The rational checker tests consistency of U⁻¹U with the identity. Time evolution and planar rotation supply two independent fixed directions. Independence follows already at launch from vx > 0 and the radial velocity of the middle body relative to either outer body. Their span V is isotropic since energy and angular momentum commute. The symplectic quotient V^Ω/V, where V^Ω denotes the symplectic orthogonal, has dimension four. The two fixed directions and the dual quotient give four neutral factors in the characteristic polynomial.

For the reduced return write the reciprocal quadratic factors as X² − zᵢX + 1. Then z₁ + z₂ = tr(P) − 4 and z₁z₂ = e₂(P) − 8 − 4(z₁ + z₂), where e₂ is the sum of the 28 principal minors of size two. Strictly separated real roots inside (−2,2) give four simple unit-modulus multipliers and bounded linear iterates on the quotient.

Write z = 2 cos θ and C₀ = 2, C₁ = z, Cₙ₊₁ = z Cₙ − Cₙ₋₁. The [rational checker](validate.py) evaluates Cₙ at a dyadic centre exactly. On the interval enlarged to include that centre the derivative satisfies

```math
|C_n'(z)|=n |\sin(n\theta)/\sin\theta|\leq n^2.
```

The inequality follows by summing a geometric progression or induction. If sin θ has positive lower bound b, improve the bound to min(n²,n/b). The implementation rounds b down by integer square root. A single inflation by the derivative bound times the largest distance from the centre covers the interval. Disjoint Cᵢ(z₁) and Cⱼ(z₂) for all nonnegative i,j with 1 ≤ i+j ≤ 24 exclude both signs of mixed resonances and pure resonances. The affine contraction and spectral tests use no target frequencies.

## Scope of a stored receipt

The decimal inputs are supplied separately. The checker recreates their dyadic centres with python-flint. In `flight` the step count is followed by the radius, distance bound, eight centre components, eight terminal tube components, eight field components and 64 row-major derivatives. `exclusion` gives the tube count and a positive lower bound on the exclusion margins. Arb scalars use hexadecimal m,e,r,f for m·2ᵉ ± r·2ᶠ. The file records launch, worker and record digests. Hashes protect against accidental change. Stored arithmetic assumes the native enclosures. Recompute the integrations to check that assumption. Other builds may give different bounds, and the replay then requires the same root cube, compatible spectral enclosures and the same conclusions.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
