# A logarithmic bound at a physical inertia peak

Assume three planar unit masses with $G=1$, barycentre fixed at zero, $E=-1$, $J=0$ on a complete collision-free orbit. Put $R=\sqrt I$, $U=\sum 1/r_{ij}$ and $f=RU$. We obtain

$$
 \frac{100}{61}\le U\le\frac{100}{39}
 \quad\Longrightarrow\quad \sup R<2.318.
$$

These bounds on U mean exactly $\sup|2/U-1|\le11/50$. A second pair of rows proves $\sup R<2.305$ for the narrower layer $\sup|2/U-1|\le21/100$. No extremum of the diameter or recurrence of a marked syzygy is assumed.

## Comparative inputs

Use the [outer estimate](../first-fifth/narrow22.md) to start with $\sup R<2.94$. In that estimate alone, the exterior Jacobi length is also denoted by R. We use its conclusion for inertia. The exact [outer checker](narrow22.py) is unchanged. The peak argument follows [Peak](../turn-barrier/peak/Peak.md) and [Fifth](../first-fifth/). We estimate the logarithmic loss directly in the shape clock and feed the provisional bound back into the same step. The suggestion to couple the radius on the current strip came from the theory team.

## From a full history to a single descent

Consider a closed row $b\le\sup R\le B$ of the table in [peak.py](peak.py). The positions, velocities and inverse distances are bounded. Time translation to a sequence tending to the supremum and continuous dependence give a complete limit with $R(0)=\sup R$. We need no marked history on this limit. At this peak $\dot I=0$ and $U\le2$. At all times $p=\dot I$ obeys $p^2\le4(2-L)(B^2-R^2)$ by the lower parabola from $\ddot I=2(U-2)$, where L is the lower bound on U.

For the row cut $c>1/2$ take $D>F(c)/L$ with
$$
 f_0(y)=(1-y)^{-1/2}+2(1+y/2)^{-1/2},\qquad
 F(y)=(1-y)^{-1/2}+2\sqrt{3(1+y)}/(1+2y).
$$
Here D is a radius cutoff. Until reaching $R=D$ there is exactly one normalized square $1-y=r_{jk}^2/I$ with $y>c$, with fixed labels. Indeed $f\le5/\sqrt2$ when all squares are at least $1/2$, and otherwise $f_0(y)\le f\le F(y)$ by convexity. Both comparison functions increase above $1/2$. Let $\rho=y(0)$ and choose a time orientation with $y'(0)\le0$, where $d\tau=dt/I$ and primes denote derivatives in $\tau$. We have $\rho<Y$ once $f_0(Y)>2B$.

## Restoring coefficient

On a strip $\alpha\le y\le e$ and $R\ge d\ge D$, the side equation from Peak and the positive even series correction from Fifth give
$$
 -y''/y\ge
 2LR^2 +g(e)R+6R[f_0(\alpha)-LR]_+-4(2-L)B^2
 +\frac{10(1+2e)}{e(2+e)}d[Ld-f_0(e)]_+ ,
$$
$$
 g(y)=\frac{2}{y}\left(\frac{1+2y}{(1+y/2)^{3/2}}-\frac1{\sqrt{1-y}}\right).
$$
The function $g$ decreases because $yg(y)/2$ is concave by differentiation and vanishes at zero. This justifies taking the right strip endpoint. The sum of the inverse three-halves powers of the other squares at mean $m=1+y/2$ exceeds $2m^{-3/2}$ by at least $5(f-f_0(y))/m$. The coefficient ratio in even degree $2j$ is $(4j+1)/m$ for $j\ge1$. The last term uses the decreasing coefficient of $R(f-f_0)$ and $f\ge LR$. The first line before that correction is concave up to the kink $R=f_0(\alpha)/L$ and increasing thereafter by the checked derivative. Take the smaller lower estimate at d and the clipped kink. Denote the result by $K(d)$. Positivity already holds with $d=D$. Thus y strictly decreases after launch and reaches the radius cutoff in finite time, still with $y>c$. Otherwise the uniform negative second derivative would force y below c.

## Retaining the size in the angular clock

Use $y=\rho-(\rho-c)v^2$, bin $\rho\in[l,h]$ and $v\in[(i-1)/n,i/n]$. If $K_i$ is the available bound and $\alpha_i$ the lower strip endpoint, put
$$
 Z_i=\sum_{j=1}^i 2 K_j\alpha_j(2j-1),\qquad
 m_i=\min\{Z_{i-1}/(i-1)^2,Z_i/i^2\},
$$
dropping the first ratio at $i=1$. The derivative of $y'^2/(\rho-c)$ in $v^2$ is $-2y''$. The integrated lower bound is affine in $v^2$ on the step. Dividing by $v^2$ therefore attains its minimum at an endpoint, with the finite one-sided bound on the first strip. This gives
$$
 B^2\Delta\tau_i\le d_i=\frac{2B^2}{n}\sqrt{(h-c)/m_i}.
$$
The calculation also holds on a partial final strip.

The exact identities $(\log I)'=p$ and $(\log I)''=2I(U-2)$ imply, at every point through step i,
$$
 \log\frac{I(0)}{I}\le\frac{A_i}{B^2},
 \qquad A_i=\sum_{j\le i}d_j\left(2\sum_{k<j}r_kd_k+r_jd_j\right),
 \quad r_j=[2-\max(L,f_0(\alpha_j)/B)]_+ .
$$
Here $I(2-U)\le B^2r_j$. The diagonal term is the integral over the triangle inside one step. All summands are nonnegative, so extending to a full estimated step is safe. Consequently
$$
 I\ge b^2 E(A_i/B^2),\qquad E(z)=1-z+z^2/2-z^3/6.
$$
This cubic is decreasing and lies below the exponential $e^{-z}$ for $z\ge0$. This proof does not assume that I decreases throughout the descent.

For the current strip first use $K(D)$ to get a provisional $A_i$. Recompute the coefficient using the lower radius $\sqrt{\max(D^2,b^2E(A_i/B^2))}$ rounded down. Use the larger of the two K bounds to finalize the step, then proceed. The provisional sum already covers the whole actual prefix, so this implication is not circular. Even when the trajectory stops inside the strip its unfinished part can only enlarge the upper estimate. The final retained lower bound is strictly above $D^2$ on every row, contradicting first arrival.

## Arithmetic and origin

[peak.py](peak.py) adapts the [one-fifth calculation](../first-fifth/variable.py). Decisions use exact integers, scale $S=10^{10}$, with outward division and integer square roots. The lower coefficient uses L rounded down in its two plain terms and up inside the positive part. The kink is rounded down before clipping. On $.6\le y\le.948$, $1\le R\le3$ we have $f_0<7$, $|g|<30$ and absolute slopes of the rounded pieces below 200. Subtracting $1024/S$ covers the one-unit kink shift. The retained numerator uses $b^2,B^2$ in units of $S^{-2}$ and the sum A in units of $S^{-3}$. Its cubic is evaluated before the final floor.

Run `python3 -IB narrow22.py` and `python3 -IB peak.py`. The [peak trace](peak.txt) lists row endpoints and cut in thousandths, followed by Y, D, minimum provisional coefficient and final positive squared-size margin in units of $10^{-10}$. The first full grid has margins at least $88760645/10^{10}$. The second grid is a sensitivity check of the same proof. The narrow rows cover $[2.305,2.318]$ separately.

## Cross-check by chords and a rational exponential bound

The [second calculation](chords.py) uses the chord integration in the [earlier comparison](../first-fifth/review/Review.md) at a different scale and with $L=100/61$. On each row use 144 subintervals of $w=v^2$ with $w_i=i(i+144)/(2\cdot144^2)$ and initial bins of width $1/1250$. To minimize the piecewise quadratic lower estimate, use the coordinate $100R$. The kink is then exactly $61F$ for the lower bound $F$ on the shape potential, with no interpolation loss.

For each step integrate the affine lower bound on $-2y''$ in w and use the chord of that concave primitive. With the chord endpoints denoted by $Z_0,Z_1$ on this step, the bound for $B^2\Delta\tau$ is
$$
 \frac{2B^2\sqrt{h-c}\,\Delta w}{\sqrt{Z_0}+\sqrt{Z_1}}.
$$
The running triangular sum is evaluated in the shape clock as above. With $x=A_i/B^2$ replace the cubic by
$$
 e^{-x}\ge\max(0,1-x/128)^{128}
$$
using seven downward-rounded squarings. As in the primary program, take a provisional lower bound on the same step, then make one refinement starting from its original entering values. Every estimate bounds partial steps too. In [chords.txt](chords.txt) the first five columns are the three row parameters in thousandths, the step count and the bin denominator. The remaining columns are Y, D, minimum restoring coefficient, maximum loss A and the final lower bound on $I-D^2$ in units of $10^{-11}$. The least final margin exceeds .00898. The two calculations test the same mathematical mechanism.
