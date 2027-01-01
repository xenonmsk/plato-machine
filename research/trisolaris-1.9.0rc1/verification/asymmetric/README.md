# Reversal of the period ordering for three different masses

The third body can orbit in either direction relative to a close pair. At the same energy and the same absolute winding counts, which direction gives the shorter period? On the [equal-mass sample](../annuli/README.md) counter-rotation gave longer periods. Here we find **both signs** for each choice of the close pair among masses 1, 2 and 3. A change occurs between adjacent tested integers for every choice.

## Finite results

Set G = 1 and E = −1. The masses in each row are ordered as (inner a, inner b, outer c). Let T₊ and T₋ be the least labelled inertial periods with pair windings (p,1,1) and (p,−1,−1). Bounds below are rounded outwards from [the full table](results.json). The differences are in physical time at the specified energy.

| Masses | p | T₋ − T₊ | p + 1 | T₋ − T₊ |
|---|---:|---:|---:|---:|
| (3,1,2) | 217 | [2.1354, 2.1355] × 10⁻¹² | 218 | [−3.3513, −3.3512] × 10⁻¹² |
| (3,2,1) | 2717 | [4.72, 4.80] × 10⁻¹⁸ | 2718 | [−6.36, −6.28] × 10⁻¹⁸ |
| (2,1,3) | 978 | [1.0248, 1.0249] × 10⁻¹⁵ | 979 | [−3.1312, −3.1311] × 10⁻¹⁵ |

The [exploratory grid](receipts.json) covered p = 64, 512, 4096, 32768 in each mass order and direction. The adjacent tests added twelve integrations to the first 24. All 36 local inclusions succeeded. Different labelled winding triples distinguish the solutions after restoring the mass labels. Across all 18 pairs the counter-rotating member has smaller thickness $k=\max|2/U-1|$. Thus within this sample the thinner member can have either the shorter or the longer period. The angular momentum, checked in both inertial and Jacobi coordinates, has the sign of n in every case. These orbits address no zero-angular-momentum claim. The table does not establish a unique transition or a minimizing orbit.

The [proposed analytic derivation](clock.md) gives a negative contribution of order $|n/p|^{13/3}$ to the period difference divided by p when the inner masses differ. This competes with a positive term of order $|n/p|^5$. Balancing the two terms of the mean action suggested the adjacent-integer tests. The [test record and correction](forecast.md) distinguishes this internal follow-up from externally registered predictions. The locally recorded integer targets were correct. The original formula line had a factor-of-four transcription error in the base of the power. A separate truncation after energy normalization gave the wrong sign at all three lower integers.

For comparison with the parallel theoretical study, define $M=a+b$, $H=M+c$, $d=(a-b)/M$, $u=|n/p|$. Its two leading thickness terms give
$$
 K_0=\frac cH\left(\frac{15}{16}|d|(M/H)^{1/3}u^{5/3}+\frac74u^2\right).
$$
For all six solutions at p = 32768 the measured intervals lie in $0.996<k/K_0<1$. For example at (3,1,2) with positive n, $k/u^2$ grows from about 1.009 at 64 to 4.940 at 32768. These are comparisons on a particular family. The computation gives explicit competitors and upper bounds on an infimum. It supplies neither a matching lower bound nor an asymptotic error constant.

## Run and inspect

Use Python 3.10 or later. The stored arithmetic, tests and independent numerical check use only the standard library. From this directory run

```sh
python orbit.py
python tests.py
python cartesian.py
```

To repeat all integrations, use the [native build dependencies](../annuli/README.md#reproduction). The last command below instead produces a single orbit with a receipt.

```sh
bash build.sh
python orbit.py --integrate
python orbit.py --solve 3 1 2 217 -1 --steps 80 --power 70
```

The five integers are a, b, c, p, n. The solver accepts masses 1 to 10,000, $8\le p\le100000$, $0<8|n|\le p$ and coprime windings. A rejected trial is inconclusive. The mesh has 20 to 512 steps and the radius exponent is between 48 and 147. In [the launch table](results.json) x and vy are decimal intervals in body order. The other coordinates vanish. The intervals enclose a solution. Arbitrary interior points need not return.

[The Cartesian control](cartesian.py) uses a separate twelve-coordinate numerical integration with decimal arithmetic, computing the inverse squared distance first and taking its series square root. The largest alignment or energy residual for the 36 reconstructed starts was below $10^{-28}$. For each adjacent comparison the control erases the difference by rounding both physical periods to the same value. It rounds unknown initial coordinates to 17 decimal places and performs one five-variable Newton correction on each solution separately. All six resulting period differences fell inside their respective intervals. This is a numerical consistency check on common input data. Its integration and Newton errors have no rigorous bound.

## Why a half-turn works

The [worker](half.cpp) integrates relative vectors $X=q_2-q_1$ and $Y=e(q_3-(a q_1+b q_2)/M)$ in $s=\sqrt M\,t$. The scale e is an unknown. With $F(z)=z/|z|^3$ and $F_\pm=F(Y+\frac bM e X),F(Y-\frac aM e X)$ respectively, the equations are
$$
 X''=-F(X)+\frac{ce^2}{M}(F_- - F_+),\qquad
 Y''=-\frac{He^3}{M^2}(aF_++bF_-).
$$
Both positions start at (1,0) with vertical velocities v and w. The independent circular guess has $v=1$, $w=n/p$, $e^3=Mw^2/H$. At the unknown time h near $\pi p/(p-n)$, set $\phi=\pi n/(p-n)$. Require Y parallel to the ray at angle $\phi$, X antiparallel, and both velocities perpendicular to that line. Four scalar equations determine v,w,e,h. There is no exchange of unequal masses at the endpoint.

Reflections in the initial and final lines reverse time. Their product advances time by $2h$ and rotates both Jacobi vectors by $2\phi$ modulo $2\pi$. The lifted half-turn increments are $\pi+\phi$ and $\phi$. Indeed the worker bounds the angular rates with the prescribed signs on every tube and their absolute values times h below 6 and 1.5 respectively. The side tests then select the indicated lifts. After $2(p-n)h$ in s both positions and velocities repeat. The inequality $|Y|/e>|X|$ ensures both far pair vectors are homotopic to Y through nonzero vectors. Coprimality precludes any repeated traversal.

At initial length the positive potential and binding energy are
$$
 U=\frac{ab}{|X|}+ce\left(\frac{a}{|Y+(b/M)eX|}+\frac{b}{|Y-(a/M)eX|}\right),
 \qquad B=U(0)-\frac{ab}2v^2-\frac{M^2c}{2He^2}w^2.
$$
The normalized period is $2(p-n)h B^{3/2}/\sqrt M$ and thickness is $\max |2B/U-1|$. Reflection preserves U. For an additional scale check, the worker transforms the second alignment into initial coordinates after relabelling the inner pair and renormalizing both lengths. The arithmetic audit checks agreement of its normalized period and endpoint potential ratio.

## Trust boundary

The C++ worker uses Arb at 224 bits with the [shared dual Taylor operations](../annuli/jacobi.hpp). Closed Picard tubes cover the trajectories and derivatives in v,w,e. The time column comes from the endpoint vector field. The order-22 coefficient on each tube bounds the remainder after degree 21. The potential polynomial uses the same remainder convention. On a subinterval where the derivative enclosure excludes zero, endpoint evaluations suffice. On subintervals touching a true alignment, a strict second derivative sign also suffices because the derivative vanishes there by reflection. This last test applies only at the solution. Residual ambiguous regions are bisected up to depth twelve and bounded by interval evaluation. The derivative remainders retain the factors 22 and 22 × 21. A lower bound for k comes from the two alignments alone.

[The rational audit](orbit.py) recomputes the infinity-norm contraction and physical scales. For residual R, shooting centre z, derivative enclosure J and point preconditioner C, it checks $\delta=\|I-CJ\|_\infty$ and $\delta+\|CR(z)\|_\infty/\rho<1$ on the radius-$\rho$ box. This implies local existence and uniqueness. Using the a posteriori radius $\|CR(z)\|_\infty/(1-\delta)$ is important for the smallest period differences. The audit computes the energy directly from the tightened input, intersects period bounds, and checks centre of mass, momentum and energy in reconstructed physical coordinates. The numbers in the JSON files are bounds computed from records. Rechecking stored records assumes the flow, sensitivity, geometry and potential enclosures. A fresh run rebuilds those enclosures and checks identity with the archived roots. The written reductions, interval library and implementation require independent review.

Plato machine. Research direction and coordination by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
