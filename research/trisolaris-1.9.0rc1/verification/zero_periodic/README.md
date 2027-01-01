# Fixed masses, zero angular momentum and two different periods

The problem is local. For given masses $(1,1,m)$, find non-brake periodic orbits with total angular momentum **exactly zero**, or exclude such solutions in a specified symmetric shooting box. Here $G=1$ and reported periods use energy −1. No mass is adjusted to make the angular momentum vanish.

The two branches near a figure-eight and their bifurcation have prior numerical literature. See R. Broucke, A. Elipe and A. Riaguas, [On the figure-8 periodic solutions in the three-body problem](https://www.sciencedirect.com/science/article/pii/S0960077905011756), Chaos, Solitons & Fractals 30 (2006), 513–520. We make no claim to discovery of this bifurcation or to a first proof. The present computation supplies an explicit local count, fixed-mass witnesses, a period inequality and its error bounds. It does not identify a catalogue entry merely from a decimal coincidence.

## Results

In the local box defined below the mass projection has one simple maximum $m_c$ with
$$
1.000040300578287262126893018864751402 \le m_c
\le 1.000040300578287262126893018864773482.
$$

* At the exact rational $m=1.000040300578287262126893018854$ there are **exactly two** solutions in this box. Both are collision-free, rotate with zero total angular momentum and never stop simultaneously. Their least labelled periods differ by between $2.07018$ and $2.07036$ times $10^{-43}$. The longer orbit has a real unstable multiplier and the shorter one has a simple elliptic reduced planar spectrum.
* At the exact rational $m=1.000040300578287262126893018875$ the same box contains **no solution**. This excludes only the stated class of symmetric returns in that window.
* At the critical mass the two solutions merge into a single local shooting zero. For every $0<m_c-m\le 10^{-28}$ the normalized periods of the two solutions, ordered by the first launch coordinate x, satisfy
$$
 5.23(m_c-m)^{3/2}<T_{\rm left}-T_{\rm right}<6.52(m_c-m)^{3/2}.
$$
The [period argument](period.md) uses the first variation of the half-orbit action, the full endpoint jet and an explicit bound off the periodic locus. Neither the sign nor the exponent is inferred by regression.

Two separate pairs are also included at $m=1$ and $m=1.00003$, each over the entire closed interval of mass half-width $2^{-82}$ around that value. Existence, sign and the spectral split are local to those individual boxes. No continuation to the fold from those more distant examples is assumed. [Full numerical bounds](results.json) and [dyadic records](receipts.json) give the intervals including both a priori and a posteriori localization data.

| Third mass | Left period minus right period | Full syzygy word | Left / right |
|---|---:|---|---|
| 1 | ≈ 1.50013 × 10⁻⁶ | 312312 | unstable / simple elliptic |
| 1.00003 | ≈ 1.93844 × 10⁻⁷ | 312312 | unstable / simple elliptic |
| 1.000040300578287262126893018854 | ≈ 2.07027 × 10⁻⁴³ | 312312 | unstable / simple elliptic |

In particular the mass triple, zero angular momentum and the entire syzygy sequence do not determine the period or linear stability. No nonlinear stability statement follows. These motions have repeated collinear alignments. They belong to a different regime from the [hierarchical cancellation by varying mass](../annulus_check/zero.md).

## Physical reconstruction and event proof

Work initially with positions $(-1,0),(1,0),(0,0)$. For the recorded pair $v=(x,y)$ the velocities are $3mv/(2+m),3mv/(2+m),-6v/(2+m)$. Translation and total angular momentum vanish. With $e=1/2+2m-9m|v|^2/(2+m)$, lengths are then multiplied by e, velocities divided by $\sqrt e$ and times multiplied by $e^{3/2}$. If h is the shooting time, $T=2he^{3/2}$. Exact solutions are enclosed inside the records. A rounded midpoint need not be periodic.

Use $r=q_1-q_3,\ s=q_2-q_3,\ u=r',\ w=s'$ in the unscaled integration. Let
$$
 F(x,y,m,h)=(r_x+s_x,r_y+s_y,u_x-w_x)(h).
$$
At a zero, $s=-r$ and angular momentum conservation gives $r\wedge(u-w)=0$. The worker proves $r_x\ne0$ at h, hence $u=w$. Both ends belong to the fixed set of the reversor $(r,s,u,w)\mapsto(-s,-r,w,u)$. Applying it to the time-reversed arc closes a labelled orbit of duration $2h$.

A valid closed tube is required at every step. At least one component of relative velocity is bounded away from zero on each tube. For $r\wedge s$ each tube either proves a strict sign or requires a strictly signed derivative. Consecutive uncertain tubes use the same derivative sign and the same strict obtuse-angle test at the middle body. Opposite incoming and outgoing signs then prove a unique transverse crossing. The initial and final crossings follow from the exact endpoint constraints. The final time uncertainty in the individual verifier is also covered, with strict monotonicity across the terminal event. The first half including both ends reads 3123. Reversal and exchange of labels 1 and 2 give 312312 on the complete half-open time interval. The minimum word period is three, and a transverse periodic scalar has an even number of zeros. Thus a smaller labelled time period is impossible.

The initial approximations were obtained by refining a near-eight Euler launch around (0.347111, 0.532728) at mass one and exploring a nearby second root. A failed continuation beyond the apparent turning point motivated the augmented system. Failure of a numerical iteration carries no exclusion weight.

## Local count

The [fold worker](fold.cpp) computes the augmented system $(F,D)$ with $D=\det(F_x,F_y,F_h)$, differentiating the three shooting residuals to second order in $(x,y,m,h)$. The centre c is specified exactly by the four entries of **graph_center** in [the table](results.json). Put $R=2^{-45}$. The inverse count uses
$$
 |x-c_x|\le R/4,\qquad |y-c_y|, |m-c_m|, |h-c_h|\le R .
$$
The first inclusion for $(F,D)$ holds on the full radius R box. The second, with different centre, order and mesh at radius $2^{-78}$, puts a zero strictly inside the first uniqueness domain. This identifies them. For each inclusion take C equal to the supplied dyadic preconditioner, J the interval derivative and f the centre residual. Require $q=\|1-CJ\|_\infty$ (identity matrix convention) and $q+\|Cf\|_\infty/R<1$ with the respective radius. The posterior error is at most $\|Cf\|_\infty/(1-q)$.

For a fixed x in the narrower interval put $A=(F_y,F_m,F_h)$ and B equal to the exact inverse of the midpoint of A. The rational test
$$
 \|BF(c)\|_\infty+(R/4)\|BF_x\|_\infty+R\|I-BA\|_\infty<R
$$
proves a unique analytic graph $(y,m,h)(x)$ over the entire stated interval by contraction and the implicit function theorem. Its tangent has components $(1,-A^{-1}F_x)$ and $m'=D/\det A$ by Cramer's rule. The augmented zero gives its sole stationary point $x_c$. Evaluating the derivative of D along the graph and dividing by the independently ranged determinant of A gives
$$
 -5.64< m'(x)/(x-x_c) <-5.21.
$$
The bound at the centre is understood by continuity. In obtaining this quotient use the mean value theorem for D, not for the quotient $D/\det A$. This proves a simple maximum. Integrating the bound to either end gives a mass loss greater than $1.31\times10^{-28}$. Hence the asserted counts for the two test rationals and every mass in the stated subcritical interval follow. The comparison is exact even though the printed period difference is far below binary64 resolution.

## Validated computation

The fold worker scales the independent time variable to [0,1]. At each integration step the state, four first partials and ten symmetric second partials per component form a closed variational system. Every jet multiplication uses the full second derivative product rule. The step factor h divided by the step count is itself a jet. The gravity series follows $2d b'+3d'b=0$ with d squared distance and $b=d^{-3/2}$. Straight interval propagation at 224 bits uses 96 steps at order 34 and 172 at order 36. A Picard inclusion for the entire augmented box supplies the Taylor–Lagrange remainder at the final order. The fourth residual derivative differentiates each of the six determinant products term by term.

The [fixed-mass verifier](shooting.cpp) instead uses the [weighted first-variation flow](../arb_euler/flow.hpp) with recentered products and a symmetric terminal time interval, at 320 bits. It checks the same contraction test in three variables. The mass interval enters every force evaluation. Regular cases use state and tangent orders 40 and 26. The near-fold pair uses 80 and 45. The [flow proof](../arb_euler/README.md#proof-of-the-flow-bounds) describes the step and tangent estimates. Both methods use Arb, the same physical variables and the same event checks. External independent verification is still needed.

Let U denote the derivative of the half flight and R here denote the linear reversor. Reversal gives $P=R U^{-1}R U$ for the full map. In relative positions the velocity metric has diagonal blocks $(1+m)I/(2+m)$ and off-diagonal blocks $-I/(2+m)$. Its induced symplectic form supplies the inverse of U. Translation is removed. The commuting time and rotation symmetries give two independent fixed directions spanning an isotropic subspace. They are independent since rotation preserves collinearity whereas the launch is a transverse crossing. Symplectic duality therefore gives four unit factors, counting multiplicity. For the remaining two reciprocal indices the sum is $\operatorname{tr}P-4$ and squared difference is $2\operatorname{tr}(P^2)-(\operatorname{tr}P-4)^2$. Two distinct indices strictly inside $(-2,2)$ give simple ellipticity on the reduced planar section. One above two implies instability.

## Reproduction

Run in this directory with Python 3.10 or later. Use the [Arb build environment](../arb_euler/README.md#build-and-use) for native integration.

```sh
python audit.py --mass 1.000040300578287262126893018854
python audit.py --mass 1.000040300578287262126893018875
python tests.py
bash build.sh
python audit.py --integrate
```

The stored check assumes the recorded ODE, jet and event bounds. The last command re-integrates all eight records and applies the same mathematical tests. Fresh enclosures may differ with the build. The local mass query returns **outside** for masses beyond the specified parameter box, **unresolved** when the comparisons do not decide the count and **two** or **none** only on certified subdomains. The examples at masses 1 and 1.00003 are outside the inverse-count domain.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, software and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
