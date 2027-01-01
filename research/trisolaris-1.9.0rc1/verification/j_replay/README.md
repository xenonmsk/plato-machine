# A separate zero-momentum solver and a shortest closed motion

Fix $G=1$, energy −1 and the mass triple $(1,1,m)$ in the centre-of-mass frame. We select the [symmetric branch described below](#scope-and-normalization). The mass varies over $0<m\le1/4$. At each fixed mass we get a motion with zero angular momentum that repeats up to rotation. A rational rotation is required for a labelled inertial period.

## Results

| Input | Interval conclusion on this branch |
|---|---|
| Exactly $m=1/8$ | No labelled period through **10,335,078,827,260,887,111,811,627**. Whether the motion eventually closes is unknown. |
| $m=1/8\pm10^{-6}$ | The shortest closed motion occurs at a unique mass near 0.12499940007871595520. Its windings are $(2309,-34,-34)$ and $T\approx3707.34987083059662667$. |
| $m=1/8\pm10^{-48}$ | The smallest relative winding is 1,286,233,660,002,881,688,054,103. It also gives the shortest physical period in this mass window. |
| All $0<m\le1/4$ | The shortest labelled orbit has windings **(9,−1,−1)**. Its period is between 16.546409599928550212458593839153181654222 and 16.546409599928550212458593839153181654223. The corresponding mass is between 0.248295491853480325890188156885145089570860 and 0.248295491853480325890188156885145089570861. |
| Exactly $m=1/4$ | Relative rotation in $(0.10184387811113630,0.10184387811113632)$. No labelled period through $2.43\times10^{25}$. |

The [physical states and bounds](results.json) include four exact input masses, two solved mass boxes and eight tolerance windows. The first three fixed masses reproduce results of [the Arb study](../fixed_j/README.md). The 35 mass cells above 13/80 and the global minimum for this enlarged branch use the present calculation only.

**Why there is a minimum.** The magnitude ρ of the rotation per relative cycle increases strictly from zero and ends between 1/10 and 1/9. Thus every closed motion has at least ten relative cycles. Exactly one has ten, at ρ = 1/10. Every relative cycle takes more than 1.56 energy-normalized time units. Any competitor with eleven or more therefore takes more than 17.16. The ten-cycle solution has the shorter period enclosed above. Every comparison keeps the inner masses fixed and normalizes the energy of each motion separately.

The conclusions concern the symmetric shooting boxes, including the comparison over third masses. They do not classify all motions at fixed masses or prove stability. A decimal midpoint is only a numerical launch.

## Reproduction

From this directory, with Python 3.10 or later, run

```sh
python verify.py --compare
python tests.py
python query.py --mass 1/8
python query.py --winding 9 -1
python query.py --winding 8 -1
```

The first command recomputes the rational implications of [stored numerical enclosures](receipts.json), then checks the three common fixed-mass launches, six windows and the [direct launch](../momentum/sample/nearest.json) from the previous implementation. Each numerical comparison requires overlap. Identity of solutions depends on the uniqueness arguments below. Only the final comparison reads these earlier results.

To recompute all 129 validated flights use a C++17 compiler with Clang's 512-bit integer support. The native code uses the [earlier fixed-point arithmetic](../annulus_check/fixed.hpp) and the Python audit uses its companion interval class. There is no FLINT dependency.

```sh
bash build.sh
python verify.py --integrate --compare
python query.py --mass 1/5
```

The fresh mode uses stored trial centres and requires byte equality of the resulting enclosures. A new mass query uses the same cover plus a fresh point calculation, unless one of the four recorded point inputs is supplied. Its rational denominator must be at most $10^{12}$. Failure to include a new trial gives no exclusion. A winding query uses the entire branch. It returns a mass existence or exclusion decision by the rotation range, and includes a launch only for one of the two individually solved targets.

## Scope and normalization

Let $s=\sqrt2\,t$, $X=q_2-q_1$, $Y=e(q_3-(q_1+q_2)/2)$ in preliminary units. The unknowns are $v,q,h$, with q a length parameter and h the quarter-flight time in s. Use
$$
 \alpha=\frac{m}{2+m},\qquad e=\frac{8m^2q}{2+m},\qquad
 \lambda=2mq e=\frac{e^2}{4\alpha},\qquad \sigma=\frac{\lambda^2}{q}.
$$
Start $X=Y=(1,0)$, $X'=(0,v)$, $Y'=(0,-\lambda v)$. The angular momentum divided by $\sqrt2$ is $v/2-2\alpha\lambda v/e^2=0$ identically. The coordinate equations use
$$
 Y=(1+\sigma U,-\lambda V),\qquad (U,V,U',V')(0)=(0,0,0,v).
$$
With $F(z)=z/|z|^3$ and $F_\pm=F(Y\pm eX/2)$ the dynamics are
$$
 X''=-F(X)+\tfrac12 me^2(F_--F_+),\quad
 U''=-(F_++F_-)_x/2,\quad V''=me(F_++F_-)_y .
$$
Indeed $Y''=-(2+m)e^3(F_++F_-)/4$ by Newton's law. Put $A=1+\sigma U$, $Q=V/A$. The three residuals at h are
$$
 X_x-\lambda QX_y,\qquad X'_y+X'_x X_x/X_y,\qquad U'+q Q V' .
$$
They equal $X\cdot Y/A$, $X\cdot X'/X_y$, $Y\cdot Y'/(\sigma A)$. The terminal guards give $X_y,A>0$. Thus their zeros coincide with those of the [first boundary problem](../fixed_j/proof.md). Its outer variables are $a=(2+m)U/2$ and $b=-V$. The scaled equations extend through $m=0$ with $(v,q,h)=(1,1,\pi/2)$ at the zero. There is no physical claim at the limiting mass.

## Numerical proof

[The worker](flight.cpp) propagates the state and its first derivatives in $v,q,m$. The time column is the endpoint field inserted into the derivative of the terminal formulas at fixed parameters. The force series use square roots of squared distances, then reciprocals and convolutions for inverse cubes. [Integer arithmetic](../annulus_check/README.md#arithmetic-and-integration) rounds outwards with 202 fractional bits. This differs from the Arb inverse-power recurrence, with a different step partition and terminal equations. Both implementations use a Taylor remainder on a Picard tube, the same Jacobi geometry and common reflection argument.

At each step the trial tube strictly contains the initial augmented state plus the time span times the augmented field on that tube. The order N coefficient evaluated over the tube bounds the Lagrange remainder after summing coefficients 0 through N−1 at the beginning. Step powers are included in the coefficients. After reaching a dyadic time near the midpoint of h the final signed tube covers the entire remaining time interval. The signs of both angular velocities, the total angular travel bounds and the segment clearance hold on every tube.

| Mass interval | Range of q | Range of h | Existence bands |
|---|---|---|---:|
| [0, 13/80] | [0.75, 1.25] | [1.50, 1.58] | 20 |
| [13/80, 79/400] | [0.95, 1.05] | [1.47, 1.54] | 14 |
| [79/400, 89/400] | [0.95, 1.05] | [1.44, 1.50] | 10 |
| [89/400, 6/25] | [0.95, 1.05] | [1.42, 1.47] | 7 |
| [6/25, 1/4] | [0.95, 1.05] | [1.40, 1.44] | 4 |

Each row uses $299/300\le v\le301/300$. At order 12 with 36 steps, for the full shooting Jacobian J on each wide box, [exact rational arithmetic](verify.py) constructs the inverse C of the matrix of interval midpoints and verifies a row norm of $I-CJ$ below 0.70 with weights $(1,13/2,9/4)$. Thus for each mass, two different zeros cannot coexist in the wide box. No existence conclusion is needed from this norm alone.

Divide each mass interval into the indicated number of equal closed bands. Use 32 steps, order 12 and widths given by **slab_rows**. For each band let z be the centre of the local shooting box with radii R, $F_0$ the centre residual at the midpoint mass, L the mass partial on the box and band, and δ the half-width in m. With a new point C per band, verify
$$
 |(CF_0)_i|+\delta |(CL)_i|+\sum_j |(I-CJ)_{ij}|R_j<R_i.
$$
The preconditioned map contracts and maps the whole box into its interior at every mass. Each local box is contained in the respective wide box. At a transition to a new wide box the last local box also lies inside the next wide box. This proves the roots agree at every seam. No identification by numerical proximity is needed.

At each fixed-mass point or inverse angular target, the order is 23 with 208 steps and radius $2^{-147}$. For a prescribed rotation j/d add the fourth equation
$$
 m^3 S-\tan(\pi j/(2d))=0,\qquad S=16q^2Q/(2+m)
$$
and vary m as the fourth unknown. Apply the same contraction with zero external mass width. The a posteriori error is at most the maximum centre correction divided by one minus the unweighted contraction norm. For fixed masses use the centre value of S plus its derivative bound times this error. The angular constants use the arctangent identity at 1/2 and 1/3 and alternating series with explicit remainders. For the prescribed angle, sine and cosine use their first 23 nonzero terms at the lower bound of the argument, adding the interval width and a Taylor remainder.

## Geometry and clocks

The positive lower bounds for $|X|^2$ and $|Y|^2-e^2|X|^2/4$ give collision exclusion and preserve the winding of Y along the straight deformations to the two outer pair directions. The angular velocities of X and Y are strictly positive and strictly negative respectively for positive mass. Their magnitudes times h are below 3 and 1 on every tube, respectively. Thus the endpoint angles are $\pi/2+\phi$ and $\phi=-\arctan(m^3 S)$. Reflection about the initial line reverses the motion. Reflection about the endpoint Y axis with exchange of the two unit masses does the same there. Four quarters advance both vectors through a common rotation of $4\phi$. The relative angle increases strictly by $2\pi$ per such cycle. Collinearities are transverse and occur exactly twice per cycle. There is no simultaneous stop. The shape repeats and the labelled inertial state closes precisely when $\rho=-2\phi/\pi$ is rational. For $\rho=j/d$ reduced, closure first occurs after d cycles and the windings are $(d-j,-j,-j)$.

The binding energy and physical time per cycle at normalized energy −1 are
$$
 B=1+\frac{me}{1+e/2}+\frac{me}{1-e/2}-\frac{v^2}{2}-2\alpha(2mqv)^2,\qquad P=4hB^{3/2}/\sqrt2.
$$
The implementation bounds P from below by 1.56 on all 55 existence bands. Physical states use lengths multiplied by B and velocities in auxiliary units multiplied by $\sqrt{2/B}$. The only nonzero entries at launch are abscissae and vertical velocities.

## Mass derivative and finite exclusions

The derivative of the root solves $z'=(I-CJ)z'-CL$. A box mapped strictly inside itself gives a derivative enclosure. Three further interval iterations sharpen it. Apply the chain rule to S, using the endpoint field for the time partial. Then
$$
 \frac{\rho'(m)}{m^2}=\frac{2(3S+m S')}{\pi(1+m^6 S^2)} .
$$
The right side lies in (18,26) up to 13/80 and in (14,26) over the extended domain. Consequently each admissible rational value determines a unique m, and the labelled periodic masses are countable and dense. The endpoint ratio $\rho/m^3$ tends to 8 at zero by the limiting solution.

A strict bracket of a rotation interval by two fractions with determinant one excludes reduced fractions of denominator less than the sum of the two denominators. This follows by decomposing the numerator-denominator vector in their unimodular basis. The code finds this bracket from a common continued-fraction prefix and checks both strict sides, the determinant and the mediant. At a fixed mass this gives an exclusion time by multiplying that sum by the lower bound on P. The computation at 1/8 uses only the indicated finite exclusion. Irrationality remains undecided.

One extra band covers $1/8\pm10^{-6}$ and gives $21.572<\rho'/m^2<21.575$. For each smaller mass tolerance the derivative gives inner and outer bounds on the rotation range by the mean value theorem. The outer bracket excludes smaller denominators, while its mediant lies strictly inside the inner range. Finally $dP_{\max}<(d+1)P_{\min}$ is checked using the fixed-mass launch box enlarged by the tolerance times the derivative radii. This proves the shortest relative winding gives the shortest physical period in each tested window.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, software and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
