# Continuation and derivatives of the normalized clocks

This is the mathematical argument behind [the three parameter rectangles and nine small boxes](README.md). All bounds concern a specified symmetric branch, with translations removed and the centre of mass at rest.

## Equations and physical time

Put $M=a+b$, $H=M+c$ and $s=\sqrt M\,t$. Write
$$
 X=x_2-x_1,\qquad Y=e\left(x_3-\frac{ax_1+bx_2}{M}\right),\qquad
 F(x)=x/|x|^3,\quad F_-=F(Y-eaX/M),\quad F_+=F(Y+ebX/M).
$$
Both vectors start at $(1,0)$ with vertical derivatives $v,w$ in s. The positive scale e is constant along a flight. Subtracting Newtonian accelerations gives
$$
 X''=-F(X)+\frac{ce^2}M(F_--F_+),\qquad
 Y''=-\frac{He^3}{M^2}(bF_-+aF_+).
$$
Use unknowns $z=(v,w,e,h)$ where h is the duration in s. For $\sigma=\pm1$, put $\phi=\pi\sigma/(q-\sigma)$ and $l=\tan\phi$. The endpoint equations at h are
$$
 f=(X_y-lX_x,\ X'_x+lX'_y,\ Y_y-lY_x,\ Y'_x+lY'_y)=0.
$$
On the wider continuation cells the second component is replaced by $X\cdot X'$. At a zero of the first component this equals $X_x(X'_x+lX'_y)$, with $X_x\ne0$ by the endpoint projection guard. The zero sets agree.

Tube checks over every integration step bound $|X|^2>0$ and $|Y|^2>e^2|X|^2$. They exclude all collisions and give a homotopy from each exterior difference vector to $Y/e$ through nonzero vectors. The angular rates satisfy
$$
 0<h\,\frac{X\wedge X'}{|X|^2}<6,\qquad
 0<\sigma h\,\frac{Y\wedge Y'}{|Y|^2}<3/2 .
$$
The signed endpoint projections on $(1,l)$ are negative for X and positive for Y. Thus their lifted angle increments equal $\pi+\phi,\phi$. The initial and final alignments with perpendicular velocities are time-reversing reflection sections. Composing the two reflections advances the solution by $2h$ and rotates both vectors through $2\phi$, without a permutation. At reduced $q=P/N$ the labelled state repeats after $2(P-\sigma N)h$ in s. The pair windings are $(P,\sigma N,\sigma N)$. A smaller fundamental period would divide all three windings by the same integer. This is impossible since P and N are coprime. At nonrational q the reflected arc defines a relative motion with a rotation after each double arc.

The initial positive binding energy is
$$
 E=ab+ce\left(\frac a{1+eb/M}+\frac b{1-ea/M}\right)
       -\frac{ab}2 v^2-\frac{M^2cw^2}{2He^2}.
$$
It is positive on the rectangles. The Jacobi expression for angular momentum before energy normalization is
$$
 \mathcal J/\sqrt M=\frac{ab}M v+\frac{Mc}{H}\frac{w}{e^2}.
$$
On every full cell the interval for $\sigma\mathcal J$ lies strictly above zero. The sign is unchanged by physical energy scaling. Scaling lengths by E converts the physical energy to −1. The analytic clock and the least labelled period at rational q are therefore
$$
 C_\sigma(q,c)=2(q-\sigma)h E^{3/2}/\sqrt M,\qquad
 T_\sigma=N C_\sigma .
$$
Dividing by N before comparing continuations avoids a discontinuous denominator in the winding counts. Ordering and equality of the clocks give ordering and equality of the two physical periods at any fixed rational q.

## Flow enclosure

[The worker](clock.cpp) uses [outward fixed-point arithmetic](../annulus_check/fixed.hpp) with 202 fractional bits and checked products in 512 bits. It propagates the state and its first derivatives with respect to $v,w,e,c$. Time is handled separately by the vector field at the endpoint. The gravitational inverse cube W of a distance uses the series identity $2dW'=-3d'W$ with d the squared distance. The implementation recursively encloses Taylor coefficients multiplied by the corresponding powers of the step length. Each step first encloses the entire augmented trajectory by strict Picard inclusion on the elapsed-time interval. A Taylor polynomial through degree $j-1$ is followed by the degree j coefficient over that tube, by Taylor's theorem with remainder. Bounds on the vector field, its derivatives and positive distances are required throughout the tube.

| Profile | Steps | j | Variables |
|---|---:|---:|---|
| anchor | 56 | 22 | centre state for an affine cell |
| wide | 52 | 16 | state and four parameter derivatives on an affine cell |
| point | 112 | 44 | centre state for a local crossing |
| box | 108 | 25 | state and four parameter derivatives on a local box |

For the two affine profiles the worker takes equally spaced steps to the midpoint of the duration interval. A final symmetric Picard tube covers both signs of the time offset. This avoids wrapping the entire flow in the uncertainty of h. For the local profiles the step duration may itself be interval-valued. In both cases the derivatives propagated are the derivatives of the solution at fixed time, then the h column is calculated from the last vector field. The lift bounds use the upper duration, including the final extension. For each point of the larger domain each smaller duration is covered from the same initial state.

The derivative with respect to q enters only the terminal constraint, through $l'=-\pi\sigma(1+l^2)/(q-\sigma)^2$. The affine radial row has zero explicit dependence on q. Angle enclosures use [rational bounds for π and trigonometric series](../annulus_check/check.py), evaluated at both ends of the q interval using known monotonicity. The saved raw records contain flight residuals, four-by-five derivative matrices in order $v,w,e,h,c$, the positive geometric margin and the four derivatives with respect to l. The centre profiles return residuals only.


## Continuation on the full rectangles

[The affine fit](domain.py) is one expression per rectangle and orientation. Let $p$ be the lower ratio endpoint and $c_0=6-a-b$. Fit $z_0(q,c)=z_1+d_q(q-p)+d_c(c-c_0)$ from the two original shooting centres at $(p,c_0),(p+1,c_0)$ and the new numerical centre at the lower integer ratio with the outer mass near equality. The same component radii R are used on every cell of that rectangle. Their values and the exact mesh are in **CASES**.

For the centre $(q_b,c_b)$ of each cell evaluate $f_0=f(z_0(q_b,c_b),q_b,c_b)$. Over the full cell with $|z-z_0|\le R$ enclose $J=f_z$, $P=f_q$, $A=f_c$ and invert the midpoint of J by exact rational elimination to obtain C. Define $L=I-CJ$. The componentwise estimate tested for half-widths $s_q,s_c$ is
$$
 |Cf_0|+s_q|d_q-Ld_q+CP|+s_c|d_c-Ld_c+CA|+|L|R < R .
$$
Absolute values of intervals mean upper absolute bounds here. Indeed, the second and third terms bound the variation of the preconditioned residual evaluated along the affine centre. The last term bounds the derivative of the fixed-point step in the offset coordinates. Thus the preconditioned map is a contraction taking each translated box into its interior. In particular J is invertible and there is a unique root in the moving box. The analytic implicit function theorem and equality of the boxes on shared faces give an analytic solution on the rectangle. The maximum row bounds including the centre defect are below 0.825, 0.538 and 0.398 respectively. The three meshes contain 132, 16 and 4 oriented cells.

At $c=c_0$, [the checker](verify.py) verifies strict containment of the four original integer-endpoint boxes per rectangle. It also requires every overlapping part of a small crossing box to lie inside the same affine tube. Thus the three derivative tests per rectangle apply to the same two sheets as the original witnesses. The two different endpoint formulations used here have identical physical zeros. The matched boxes have positive clearance and compatible orientation.

## Derivatives and the zero graphs

[The local checker](bridge.py) repeats the same contraction with constant centre. For the centre residual it tightens each root enclosure to $\|Cf_0\|_\infty/(1-\|L\|_\infty)$. This gives an interval $D_0$ for $D=C_- - C_+$ at the centre parameters. On the entire small box solve
$$
 z_\lambda=-C f_\lambda+L z_\lambda,\qquad \lambda=q,c,
$$
with Neumann bound $\|L\|_\infty \|Cf_\lambda\|_\infty/(1-\|L\|_\infty)$ for the error from the first term. Three interval substitutions tighten these derivative enclosures. Differentiating both E and $C_\sigma$ including their explicit parameter dependence then gives $D_q<0$ and $D_c>0$ over each small box. The centre-line roots are enclosed by
$$
 q_b-D_0/D_q\quad\text{at }c=c_b,\qquad
 c_b-D_0/D_c\quad\text{at }q=q_b .
$$
Both intervals lie strictly inside the tested ranges. The mean value theorem thus gives opposite signs on the respective ends of the two centre lines. On the whole ratio interval of each small box the estimate
$$
 |D_0|+s_q |D_q| < s_c\inf D_c
$$
gives opposite signs on the two mass faces. Strict monotonicity gives exactly one zero at each such q, forming an analytic graph of slope $-D_q/D_c>0$. At fixed mass $c_b$, the two example rational ratios are checked on opposite sides by the signed bounds $N(D_0+(q-q_b)D_q)$.

This establishes existence of local crossings with definite orientation. It does not certify the absence of other crossings on the larger rectangles. Continuation of the two shooting sheets is logically distinct from continuation of a common zero graph joining the nine boxes.

Plato machine. Research direction by Konstantin Maltsev. Mathematics and software by AI agents.
