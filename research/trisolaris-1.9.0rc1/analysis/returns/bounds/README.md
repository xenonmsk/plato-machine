# How much can a shooting error move the clock?

The [S2 experiment](../protocol.md) fixes a release plane, an even reflected mark count and two comparison signs. The experiments below test three different assertions.

- The time between two genuine brakes can be enclosed accurately using endpoint data. No normal form is needed for this step.
- The leading shift at the **specified rational frequency** and the leading shift at the **observed launch** are different quantities. Each can be tested against the same measured clock.
- A sign that works at the chosen starting brake can fail at the opposite brake of the *same physical orbit*.

## Replay

Use Python 3.10 or newer. Run from this directory. The cycle calculation also requires the interval dependencies of the [normal-form calculation](../../../verification/normal_form/README.md). All commands here assume the stored flow enclosures. They neither search for roots nor reintegrate the flights.

```sh
python tests.py
python assess.py ../examples/14-positive-0/launch.json ../examples/14-positive-0/proof.json 14 positive
python limits.py -o limits.json
python cycle.py -o cycles.json
```

Replace proof.json by mass.json in the q = 14 example to test the whole mass domain of that record. The [assessment](assess.py) binds the [frozen inputs](../plan.json), verifies the positive-mass shooting record, checks the event record and compares on the common energy −1. The optional --assume-q skips event checking and yields a conditional calculation only. The winding is **never** inferred from agreement of times. For fresh integration see the [return verifier](../../../verification/return_proof/).

## A finite stationary-action bound

Use unit initial base, $G=1$, ordered positive masses $(a,b,c)$ and simultaneous rest at launch. Let $z=(x,y,t)$ give the upper vertex and proposed time to the other brake. Let $u(z)$ and $v(z)$ be the four terminal relative positions and velocities in the order $(q_1-q_3,q_2-q_3)$. Let $K$ denote the [kinetic metric](../../../verification/arb_mass/README.md#enclosing-a-family), so the relative canonical momenta are $Kv$. The positive binding energy is

$$
 e=ab+\frac{ac}{\sqrt{(x+1/2)^2+y^2}}+
 \frac{bc}{\sqrt{(x-1/2)^2+y^2}} .
$$

Normalize each trial to energy −1. The normalized terminal position, momentum and time become $Q=eu$, $p=Kv/\sqrt e$ and $e^{3/2}t$. Put $D=u^TKv$. Even when the terminal velocity does not vanish, the normalized abbreviated action $W$ satisfies

$$
 S(z)=\frac W2=e^{3/2}t+\sqrt e\,D,
 \qquad dS=\tfrac12 p^T dQ .
$$

Indeed the derivative of dilation equals kinetic energy plus total energy. Integrating this identity from rest gives the formula for $S$. The variation of the abbreviated action at fixed energy consists of the endpoint momentum terms. The initial momentum vanishes. In particular the formula holds when the **terminal time varies**. Expanding it gives the separate consistency test

$$
 3t\,de+2e\,dt+2u^T K\,dv+v^T K\,du=0 .
$$

Suppose a collision-free differentiable flight is enclosed on a rectangular shooting box about $z_0$ with independent radii $h_i$. For a root $z_*=z_0+d$ in the box, $v(z_*)=0$. Throughout this argument fix the masses. An interval calculation can cover many such choices simultaneously. With $J_v,J_Q$ the derivatives of $v,Q$, substitute the integral of $J_v$ from the root into the equation for $dS$. Writing $z_s=z_0+sd$ gives

$$
 S(z_*)-S(z_0)=
 -\frac12\int_0^1\int_s^1
 \frac{d^T J_v(z_r)^T K J_Q(z_s)d}{\sqrt{e(z_s)}}\,dr\,ds.
$$

The triangle has area $1/2$. Thus an interval matrix
$B=-[J_v]^TK[J_Q]/(4\sqrt{[e]})$ gives a sufficient finite bound

$$
 S(z_*)\in S(z_0)+
 \sum_i B_{ii}[0,h_i^2]+
 \sum_{i<j}(B_{ij}+B_{ji})[-h_i h_j,h_i h_j].
$$

This is quadratic in the box radii for bounded derivatives. Use the entire terminal tube in $J_Q=eJ_u+u\,\nabla e^T$. The last columns of $J_v,J_u$ are terminal acceleration and velocity. The [clock code](clock.py) intersects the stationary estimate with direct substitution for $e^{3/2}t$. If a proposed *uncorrected* window and its flow bounds are supplied, this bound is valid for every root in the window without knowing any of those roots. It gives no existence claim by itself.

## Testing a proposed window

[The endpoint test](tube.py) accepts a centre, three radii, ordered masses, terminal position and acceleration bounds, centre velocity and a fixed-time tangent matrix over the entire box. It does not read the previous root, inverse or period. The positions and velocities are relative Cartesian components. The first two derivative columns of each endpoint quantity are the negative sums of the two like position columns of the tangent map. The supplied acceleration encloses the last velocity derivative.

In the standalone JSON data, input keys are exactly `format`, `center`, `radii`, `masses`, `qf`, `vc`, `accel` and `U`. Use format `trisolaris.endpoint-window.v1`, three rational strings per input vector, four pairs of rational strings for each endpoint vector and eight rows of eight pairs for $U$. The standalone format is for a single mass triple. Run `python tube.py window.json`. The caller must justify the flow bounds. A fabricated endpoint record does not certify any dynamics.

The code discards a terminal velocity component only when its coefficient in angular momentum is bounded away from zero. Write $f$ for the three retained components. It constructs $C$ by exact inversion of the midpoint Jacobian and uses

$$
 K_0=-C f(z_0)+(I-C[Df])[-h,h].
$$

Strict containment inside $(-h,h)$ with the corresponding weighted row norm below one gives exactly one root. Angular momentum restores the missing equation. If any residual excludes zero or $K_0$ misses the proposed box, no terminal rest occurs in the box. Otherwise the test is inconclusive. Exclusion uses the closed box. A successful rest test still needs separate checks of least period, section visits and physical lift. As a regression, the tests split the stored S2 root box in three strips. The centre strip has one root and each outer strip is excluded.

For the refined S2 input at nominal masses the full shooting box gives a normalized half-period width about $3.45\cdot10^{-71}$. Using the new midpoint inverse to recenter gives about $2.28\cdot10^{-82}$ and the stationary bound gives $8.20\cdot10^{-83}$ or less. The two formulas use common flow data. Recentring can be better for other inputs, so both bounds are retained.


## Two predictions and their observed errors

Let $q$ be the least even reflected period. With $P$ the lowest labelled period normalized to $E=-1$, the observed clock is $\Delta=P/q-P_*/2$. Two model values use the **parent's unit-base** binding energy $e_*$ and its full-return twist $T$. The forecast table uses the action vector computed from a proposed winding. The calculation at a given release instead uses the physical launch's two linear modes $u$, with $I_j=u_j^2$ and
$$
 L(u)=-\frac{\sqrt{e_*}}8\, I^\mathsf{T} T I.
$$
Here the factor $1/8$ includes the conversion to the reflected half twist. These comparisons use the same formula with different inputs. The action calculation above gives a finite bound on the true shift. Subtracting the model as an interval gives the error after verification. The margin is the smallest absolute model value minus the largest absolute error. Its positivity suffices to certify sign agreement.

| q = 14 case | Measured shift | Margin at proposed winding | Margin at observed launch |
|---|---:|---:|---:|
| [Positive](../examples/14-positive-0/launch.json) | 8.646684 | > 3.28 | > 0.575 |
| [Negative](../examples/14-negative-6/launch.json) | −8.054924 | > 0.972 | > 6.04 |

All entries are in units of $10^{-9}$. Shifts are rounded for display. The bounds apply also to the two additional mass-box receipts with independent mass radii $2^{-310}$. They apply to those isolated motions. The original forecast had no verified bound on the higher-order terms over the whole launch cone. For 22-counter, the original target was negative. Its measured shift is negative but its actual release lies in the positive cone. This is a counterexample to the geometric sign rule at finite radius, not a change of sign relative to the requested lattice vector.

## A finite obstruction even when both signs agree

Write $\rho=\max_i|u_i|$ and $E_L=|\Delta-L|$. For the two selected $q=14$ launches any integer from 1,323,881,641 through 1,399,214,596 satisfies $E_L\le C\rho^5<|L|$ at both points. These are retrospective bounds. [The finite test](envelope.py) uses integer outward rounding and rational division.

A stronger **negative result** uses just A = [14-negative-6](../examples/14-negative-6/launch.json) and B = [22-control](../examples/22-control/launch.json). Both have $\Delta<0$ and $L<0$. In particular this test does not use the wrong sign of the [other q = 22 case](../examples/22-counter/launch.json). The [checker](limits.py) establishes

$$
 \rho_B<\rho_A,\quad q_B\rho_B^2<q_A\rho_A^2,\qquad
 \frac{E_{L,B}}{\rho_B}>2.63\cdot10^{-5}>2.04\cdot10^{-5}>
 \frac{|L_A|}{\rho_A}.
$$

No bound of the form $\rho F(\rho,q\rho^2)$, with F nondecreasing in both variables and common to these two releases, can cover the error at B while proving the sign at A by **strict absolute dominance**. Divide the two requirements by their respective radii. Monotonicity would put $E_{L,B}/\rho_B$ below $|L_A|/\rho_A$. For instance this rules out $C\rho^5\exp(c q\rho^2)$ with $C,c\ge0$ for this purpose.

Even allowing explicit growth in q, the same two observations give
$$
 \frac{E_{L,B}}{q_B^3\rho_B^5}>618000>510000>
 \frac{|L_A|}{q_A^3\rho_A^5}.
$$
Consequently $Cq^a\rho^b$ cannot satisfy both requirements for $a\le3$ and $b\ge5$. Indeed the ratio of the proposed error limits at B and A is at most $(q_B/q_A)^3(\rho_B/\rho_A)^5$. The obstruction is specific to these finite points, this norm, this polynomial and this sufficient sign test. It does not disprove an asymptotic law, a signed bound, a bound with directional dependence, or an estimate using the maximum radius along a cycle.

## Phase dependence and cycle averages

[The cycle calculation](cycle.py) uses the checked physical markers. The two brakes are counted once and interior marks twice, the second time with both momenta reversed. To go from energy −1 back to the parent normalization, divide the marked shape momenta by $\sqrt{e_*}$. Translate the positions by the parent shape. With the [fixed normal form](../../../verification/normal_form/README.md), multiply all four displacements by 256 and apply the inverse linear modal basis $V^{-1}$ to get complex coordinates z. The second calculation replaces z by $z-V^{-1}W_2(z)$, a polynomial inverse through degree two. Squared moduli include the same signed-action normalization as the forecast. The computations bound the values of these polynomials and their errors against the measured shift. They do not assume smallness of the discarded terms.

| Case | $\Delta$ | Launch L | Opposite L | Mean L | Mean after quadratic change |
|---|---:|---:|---:|---:|---:|
| 14-positive-0 | 8.65 | 4.61 | −295.53 | −729.63 | 76.61 |
| 14-negative-6 | −8.05 | −7.05 | −63.23 | −1,302.46 | −721.13 |
| 22-control | −6.25 | −12.89 | −13.49 | −303.34 | −89.92 |
| 22-counter | −13.54 | 0.32 | −71.09 | −385.67 | 21.00 |
| probe-223 | 5.97 | −14.78 | 6.92 | −2,591.55 | −3,656.66 |
| 26-negative-5 | −9.69 | −55.22 | −145.07 | −773.37 | −288.80 |
| 26-positive-307 | 3.45 | 1.76 | −250.64 | −377.48 | −7.55 |

Entries are rounded in units of $10^{-9}$. The second brake belongs to the opposite cone in four of seven cases, including 14-positive-0. Consequently even the sign of L need not be a function of the orbit class. Naive averaging fails on each positive-shift case in this sample. The quadratic change restores the sign for 14-positive-0 but still misses other signs. These are tests on seven selected closed cycles. They do not estimate prevalence. The exploratory launches probe-223 and 26-positive-307 are separate from the direct trials.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
