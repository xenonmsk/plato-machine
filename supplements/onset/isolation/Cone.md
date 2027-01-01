# Explicit two-sided exclusion on the common layer

Take the equal unit mass planar problem with G=1, E=−1 in the centre of mass rest frame and J=0. Require collision-free motion on the whole line. Use the genuine fourteen-event orbit W of cost $k_*$ and the [chart and peak inequality](README.md). We use the existing certified peak slope 1.21 on the cube $B$ of radius $2^{-43}$ about the printed centre $c$, in the maximum norm. The exact fixed point $z_*$ is within $2^{-76}$ of $c$. The cost of the reference is strictly between 0.500190202320476068 and 0.500190202320476069.

**Claim.** Set $\eta=2^{-50}$. Every complete motion of cost at most $k_*+\eta$ entering $B$ on this section is equivalent to W. Consequently this holds throughout the open flow saturation $O$ of the interior of $B$ described in [Transport](Transport.md), including the transported event boxes. In particular use the common rational cap

$$
 q=0.5001902023204765,\qquad k_*<q<k_*+\eta.
$$

At every event of every inequivalent full survivor at this cap it is valid to require the closed complement of $O$. Apply the inverse symmetry to test membership. Rectangular hulls of images are unsafe. This result is local in phase space. It does not exclude a different full trajectory entirely outside the saturation.

## Validated chart

On the entire cube $B_0$ of radius $2^{-50}$ about $c$ use the next intersection near time $H=9.993616085505193$, exchanging bodies 1 and 3. This is a fixed-delay *window* of half-width $2^{-34}$ with a zero-time correction, not a discrete sampling assumption. A tube encloses signed area rate V of a fixed negative sign. At nominal time, the area C divided by the tube V has absolute value below $2^{-34}$. The mean value theorem gives exactly one crossing in that window. The middle label is 2. After exchange, orientation and short-gap convention agree with the base. Energy and momentum are preserved. For negative time the corresponding map is conjugated by $D=\operatorname{diag}(1,1,-1,-1)$ via reflection and time reversal. Inverting the chosen crossing uses the same window and its uniqueness, even if a different event was present elsewhere. The exact reference returns to $z_*$ by the half-step construction.

The code propagates all four derivatives with respect to the section coordinates. At the enclosing time tube each tangent column is enlarged by $2hL$ times its maximum norm, where $h=2^{-34}$ and $hL<1/2$. This dominates $e^{hL}-1$. The correction is $v-X\,dC(v)/V$ before the exchange, with X the vector field. The derivative of the positive map lies in an interval matrix $\mathcal M$ throughout $B_0$. Its row norm is less than 24.

## Two-sided argument

A survivor as above entering B has distance at most $\eta/1.21$ from $z_*$. It is in $B_0$. Both adjacent images belong to B since $24\eta+2^{-76}<2^{-43}$. The same bound on cost applies again, in either time direction. This produces a doubly infinite sequence of displacements $w_j$ from $z_*$, entirely in the smaller cube in chart coordinates. All mean derivatives below are over segments inside this cube.

For $s=5.38$, $Q=22.7$, the independent-entry interval computation gives

$$
 \|M_2M_1-sM_1+D(M_4M_3-sM_3)D+QI\|_\infty<0.095
 \qquad(M_i\in\mathcal M).
$$

Each appearance of an interval in the products is ranged independently. In particular, off-diagonal interval errors add even when their midpoints cancel. The coefficient 0.095 is checked by rational interval arithmetic on the raw output. The C++ test only requires a weaker estimate. Multiplication by $w_j$ gives the combination $w_{j+2}+w_{j-2}-s(w_{j+1}+w_{j-1})+Qw_j$. Therefore, with $m=\sup_j\|w_j\|_\infty$,

$$
 Qm\le(2+2s+0.095)m,\qquad (2+2s+0.095)/Q<4/7.
$$

It follows that $m=0$. No supremum-attaining iterate is needed. A point in any certified transported box has a pullback to B within a bounded time. Uniqueness of the physical flow gives the conclusion there too. In a finite chain with all these bounds, moving inwards by two iterates from each end reduces the uniform displacement bound by at least the factor $4/7$.

## Reproduction and limits

The [test](check.sh) builds the derivative enclosure from [isolate.cpp](isolate.cpp), using the initial conditions and integration routine from [minimum.cpp](minimum.cpp). Compare the [record](trace) and run the [rational verification](island-interval.py). The latter includes a negative control that enlarges an off-diagonal interval.

All implications depend on the indicated shooting root and Cartesian enclosure kernel. There is no global optimality claim, no classification of other full orbits and no assertion of the same quantitative margin for perturbed masses.
