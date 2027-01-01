# Two physical comparison orbits for H1

These are **existence certificates** in the planar Newtonian problem at unit masses, $G=1$, zero angular momentum and energy $-1$. The first supplies a thin-layer example with the expected order. The second violates cyclic order in a substantially thicker layer. Neither result decides H1 at $0.10$.

| Launch | Certified thickness $\kappa$ | Raw word on the least relative period | Return in inertial space at that time |
|---|---|---|---|
| Figure eight | $(0.030230959759,\ 0.030230959760)$ | 213213 | Yes |
| Fourteen crossings | $(0.500190202320476068,\ 0.500190202320476069)$ | 21231232321321 | No |

The second trajectory has six cyclic occurrences of $iji$ and no consecutive equal labels. Its word is already cyclically reduced. Its length is not divisible by six, even after relabelling or reversal, so its projected class cannot be a nonzero power of the figure eight. Any later labelled inertial period of this motion must contain at least **259,185,209,162** least relative periods. This last assertion is conditional on a later period existing.

## Independence and replay

The two [shooting inputs](../inputs.json) use the same centres and endpoint symmetries as the [integer verifier](../reference/verify.cpp). This calculation uses relative Cartesian coordinates, the pre-existing [FLINT/Arb flow kernel](../../arb_euler/flow.hpp), a different mesh, a potential monitor based on derivatives, new shooting cubes and newly computed inverse preconditioners. The numerical estimates from the reference code are not inputs to the interval propagation. The physical symmetry argument and the launch data are shared.

Run from the source root with Python 3.10 or later, python-flint 0.9, a C++17 compiler and FLINT 3 with Arb headers. FLINT_PREFIX selects a nonstandard installation. The tested host used Clang on macOS arm64 with FLINT 3.6.

~~~sh
python verification/h1/witness/verify.py
python verification/h1/witness/tests.py
bash verification/h1/witness/build.sh
python verification/h1/witness/verify.py --integrate
python verification/h1/witness/controls.py
~~~

The first two commands use [stored dyadic enclosures](records). Repeating the integrations requires the same arithmetic behaviour for bytewise agreement. The controls rerun both arcs with the time centre shifted by $10^{-11}$ and $10^{-18}$ respectively. These fail the root test. A failed inclusion does not establish nonexistence. Independently the measured lower bound rules out a ceiling of $0.500$ on the second orbit.

The [summary](results.json) has a common scale of $10^{30}$ for physical interval endpoints and the displayed scalar bounds. Inputs, exponents, counts, labels, winding integers and rational strings are unscaled. Use the exact parameter definitions below. Decimal print precision need not equal accuracy. The reference centres below are inputs, not exact solutions. This is a computer-assisted argument with explicit trust in the software and mathematical reductions. It is not a formal proof.

## Equations and existence

Write $r=q_1-q_3$, $s=q_2-q_3$ and $F(u)=u/|u|^3$. The [worker](arc.cpp) integrates

$$
\ddot r=-2F(r)-F(s)-F(r-s),\qquad
\ddot s=-F(r)-2F(s)+F(r-s).
$$

Barycentric reconstruction gives $(q_1,q_2,q_3)=(2r-s,2s-r,-r-s)/3$. Both launches are collinear with body 2 in the middle.

* For the figure eight use $x=(-1,0,1)$, velocities $(v,-2v,v)$. The free parameters are $v_x,v_y,T$.
* For the second launch use $x=(a,b,g)$, $g=-a-b$, zero horizontal velocities and transverse velocities $c(b-g,g-a,a-b)$. Fix $a=-1.815592806844632$ and vary $b,c,T$.

These formulae give exactly zero angular and linear momenta. T is the duration of one fundamental arc. [The shooting checker](verify.py) contains the decimal input centres. The radii are $2^{-45}$ and $2^{-84}$ respectively. Each entire cube is strictly contained in its reference uniqueness cube even after downward rounding of the latter. Thus, conditional on the reference proof, these are the same roots.

For the figure eight take $A=q_3$, $B=q_1-q_2$ at T. In the other case take $A=q_2$, $B=q_1-q_3$. The three equations are $A\cdot B=A\cdot\dot A=B\cdot\dot B=0$. The endpoint is noncollinear. The state tangent applied to the two launch columns supplies the first two Jacobian columns after projection. The third uses the endpoint vector field. A midpoint Jacobian inversion supplies a nonsingular C, with the following outward bounds for the maximum norm.

| Launch | $\|C F_{\rm shot}(\text{centre})\|_\infty$ | $\|I-CDF_{\rm shot}\|_\infty$ on cube | Slabs | Monitor bisections |
|---|---:|---:|---:|---:|
| Figure eight | $<6.78\cdot10^{-15}$ | $<2.28\cdot10^{-11}$ | 38 | 249 |
| Fourteen crossings | $\le 2.0\cdot10^{-30}$ | $<9.36\cdot10^{-17}$ | 284 | 1,949 |

The first bound divided by radius plus the second is strictly less than one. The preconditioned fixed-point map contracts the closed cube into its interior. Its unique zero is the required solution.

## Continuous enclosures

The [Cartesian kernel](../../arb_euler/flow.hpp) uses 224 bits here, state Taylor remainder order 48, tangent remainder order 30 and step proposal factor 0.037. Initial-state ranges cover the nonlinear launch throughout the cube. Every step has a strict Picard tube and positive pair separations. The kernel encloses the centre flight and the tangent on the entire input box and composes affine enclosures in binary products. For the last time displacement of radius $\delta$, the local field derivative has norm bounded by L on a separate Picard tube. The code checks $L\delta<1/2$ and pads each tangent column using $\exp(L\delta)-1\le 2L\delta$. The linear mass-metric symplectic test is an additional consistency check.

Let $E=-H$ before normalization. The initial bound for H uses $K=\sum_{i<j}|v_i-v_j|^2/6$. For a relative pair state $(x,u,a)$ consisting of displacement, velocity and acceleration, the contributions to the first two derivatives of U are

$$
-\frac{x\cdot u}{|x|^3},\qquad
\frac{3(x\cdot u)^2/|x|^2-|u|^2-x\cdot a}{|x|^3}.
$$

With a fixed sign of the first derivative, the endpoint values bound the entire segment. Otherwise linear interpolation has error at most $h^2\sup |U''|/8$ on duration h. The monitor bisects until the error is below $2^{-58}$, enclosing each midpoint by a new Taylor evaluation with the full parent tube for the remainder. The final time-displacement tube is included separately. The maximum of $|2H/U-1|$ on a positive U interval is bounded at its endpoints. Point evaluations give lower bounds. Even a nominal time slightly past the solution's actual T belongs to the extended symmetric motion.

The oriented double area is $\det(r,s)$. An interval missing zero excludes an event. Otherwise a strict derivative sign and node signs decide existence and uniqueness. The only allowed zero at a node is the prescribed launch. Interior crossings are isolated in substeps shorter than $2^{-43}$ in input units. The longest side is separated on each crossing tube and determines the middle body. The last time-displacement tube excludes any crossing. Normalization multiplies position by H, time by $H^{3/2}$ and area rate by $\sqrt H$. The figure eight starts on the closed faces $\lambda=1/2$ and $\alpha=0$ of the section. Its chosen representative has positive $\beta$. The launch of the other motion already lies outside the thin layer and its transverse direction is reversed only for the section coordinates.

## Symmetries, angular lifts and least periods

The three terminal equations enforce time reversal by reflection along A with exchange of the other two labels. This follows by resolving the velocities in the orthogonal basis $A,B$ and using zero barycentric velocity. At launch the reversing symmetry is central inversion with exchange (13) for the eight, or reflection across the horizontal without label exchange for the other. By uniqueness the product of the terminal and initial reversers advances time by $2T$. This extends each solution for all real times, preserving all pair distances up to permutation and time reversal.

For the eight the product is a reflection and a three-cycle. It moves the middle label in order $2,1,3$ and reverses the area slope. Six applications give the inertial period $12T$. In the second case the intermediate reflection inserts the three internal events in reverse order with labels 1 and 3 exchanged. This gives 2123123 on the half-open interval of length $2T$. The product adds a rotation and the swap (13). Two applications give the full rotation at $4T$ and the stated 14-letter word. A shorter return by pure rotation would carry the signed crossing sequence to itself by a nonzero cyclic shift. No such shift passes the test for either sequence. This proves least relative periods, approximately 9.237681250724 and 19.987232171010 in normalized units.

For each labelled edge the dot product with its step-start direction stays positive throughout the tube. Summing principal angle increments therefore computes a continuous lift. For the eight, the six half-open blocks cancel in opposite pairs. For the 14-event return let the three first-arc lifts on edges 12, 13, 23 be $(u,v,w)$. The first reflection reverses both time and orientation, and exchanges edges 12 and 23. The complete lifts are $(2(u+w),4v,2(u+w))$. All lie in $(\pi,2\pi)$. The principal angle $\theta=4\arg(q_2(T))$ lies in $(-\pi,0)$ and is approximately −2.446184978816 radians. The end rotation follows from the reflection product, so the exact lifts differ from it by precisely one positive turn.

The [angle enclosure](results.json) gives

$$
\frac{39605788197}{101730044389}<-\frac{\theta}{2\pi}<
\frac{61300827538}{157455164773}.
$$

For these two rationals $a/b<c/d$, the integer $bc-ad$ equals one. If $p/q$ is strictly between them then $q=d(bp-aq)+b(cq-dp)\ge b+d$. Every labelled inertial period must be a multiple of the least relative period. Its multiplier would be a denominator of $-\theta/(2\pi)$, giving the stated exclusion. Nothing here proves irrationality.

[Reproduction, attribution and scope](../../../README.md)
