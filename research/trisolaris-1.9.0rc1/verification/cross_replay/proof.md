# Edge equations, continuation and the two action derivatives

Use the conventions of [the comparison](README.md). Put $M=a+b,\ H=M+c,\ s=\sqrt{M}\,t$ in unscaled length units. A prime denotes differentiation in s. Let
$$
 R=x_2-x_1,\quad S=x_3-x_1,\quad Y=S-(b/M)R,\quad F(r)=r/|r|^3.
$$
Use shooting coordinates $z=(v,w,e,h)$, with $R=(1,0),Y=(1/e,0),R'=(0,v),Y'=(0,w/e)$ at the start and h the elapsed time in s. These agree with the [previous coordinates](../clock_crossing/proof.md) after dividing their outer vector by e. For $\phi=\pi\sigma/(q-\sigma)$ write $n=(\cos\phi,\sin\phi)$ and $n^\perp=(-\sin\phi,\cos\phi)$.

## Two differential systems

[The local worker](edges.cpp) propagates the body edges and their velocities. Subtracting the three gravitational accelerations gives
$$
 R''=-F(R)+f,\qquad f=(c/M)(F(S-R)-F(S)),\qquad
 S''=-[(a+c)F(S)+b(F(S-R)+F(R))]/M .
$$
Its residuals are $n^\perp\cdot R,\ n\cdot R',\ n^\perp\cdot S,\ n\cdot S'$. Replacing S by Y or eY in the last two rows gives the same zeros since e is positive and the first two equations vanish.

[The continuation worker](wide.cpp) propagates R and the unscaled outer Jacobi vector Y. It uses
$$
 Y''=-(H/M^2)[aF(S)+bF(S-R)] .
$$
The inner velocity residual can be ill-conditioned near circular motion. Replace it by a condition on the eccentricity vector. With $K(x,y)=(y,-x)$ and $L=R\wedge R'$, define $\mathcal E=L K R'-R/|R|$. Its initial value is $(v^2-1,0)$. Differentiating cancels the central inverse-square contribution exactly, leaving
$$
 \mathcal E'=(R\wedge f)K R'+L K f .
$$
This equation is propagated as two additional components. Use $n^\perp\cdot\mathcal E$ in place of $n\cdot R'$. When the inner position is aligned, $n^\perp\cdot\mathcal E=-L n\cdot R'$. The angular guard gives $L>0$, so the replacement preserves the zero set.

Each closed tube satisfies $|Y|^2>|R|^2>0$ and the bounds
$$
 0<h(R\wedge R')/|R|^2<6,\qquad
 0<\sigma h(Y\wedge Y')/|Y|^2<3/2.
$$
Final projections obey $n\cdot R<0<n\cdot Y$. At a zero these fix the angular lifts to $\pi+\phi,\phi$ respectively since $q>100$. Both endpoint configurations are fixed by reversing time and reflecting about their respective axes. Composing the two reversors advances time by $2h$ and rotates the state by $2\phi$. The full labelled motion closes after $P-\sigma N$ such blocks. Each exterior vector has the winding of Y by straight-line homotopy. The windings have no common divisor, proving least labelled period. At irrational ratios only the rotation and block statements are used.

## Interval flow

The [coefficient engine](recurrence.hpp) uses FLINT/Arb balls with dual numbers in $(v,w,e,c)$. Durations are separate. For a distance vector u, write $D=u\cdot u$ and compute the Taylor coefficients of $d=|u|$ and $G=F(u)$ from
$$
 d_0=\sqrt{D_0}>0,\quad
 d_k=(D_k-\sum_{i=1}^{k-1}d_i d_{k-i})/(2d_0),\quad
 (Dd)G=u .
$$
The last equation is a series division by the cube of the distance, coefficient by coefficient. This replaces the inverse-cube differential recurrence used in the first study.

To advance a step of size t, find a rectangular enclosure W of the augmented state satisfying $z_0+[0,t]V(W)\subset\operatorname{int}W$ for the augmented vector field V. All denominators must be separated from zero. This prevents a first exit and gives existence on the closed step. The integrator evaluates the series through degree j−1 at the initial enclosure, then adds the absolute upper bound for coefficient j computed with initial state anywhere in W. Coefficients already include the powers of t. Taylor's theorem applied componentwise gives the endpoint enclosure. The same procedure applies to dual derivatives. The full cell worker integrates to the midpoint of h and adds a final tube for both signs of the offset. The local edge worker uses interval step lengths. In both workers the duration column is obtained from the endpoint vector field, and the q column uses $\phi'=-\pi\sigma/(q-\sigma)^2$.

| Calculation | Bits | Steps | Remainder order |
|---|---:|---:|---:|
| Full cell centre | 160 | 42 | 20 |
| Full cell derivative | 160 | 48 | 15 |
| Local centre | 320 | 104 | 54 |
| Local derivative | 320 | 76 | 23 |

## Identifying the sheets

For residual F and an interval enclosure A of its derivative with respect to z, let C be the exact inverse of the midpoint of A. For each cell we use the *same affine centre* as the original calculation. If it is denoted by $z_b(q,c)$, the cell half-widths by $s_q,s_c$ and shooting radii by R, a sufficient componentwise inequality is
$$
 |CF_b|+\sum_{\lambda=q,c}s_\lambda |C(A\partial_\lambda z_b+F_\lambda)|+
 |I-CA|R<R .
$$
Here $F_b$ is evaluated at the centre parameters on the affine predictor. All other bounds apply over the full rectangular hull. This is the mean value bound for a contracting fixed-point step in the coordinates $z-z_b$. The Jacobian is invertible, and uniqueness in the same translated box at shared faces glues the analytic branches. The new mesh sizes are $6\times4$, $3\times2$ and $2\times1$ per orientation. The new radii in v and h are larger than in the first calculation, while the other two are unchanged. Hence every old solution lies in the new uniqueness box at the same parameters.

For each of the nine local tests the constant centre and angular sign are taken from the original records. New radii are $2^{-99}$ in each shooting coordinate and c, and $2^{-94}$ in q. These boxes are strictly nested inside the original local boxes. On the part of each box inside the global parameter rectangle the entire shooting box is also strictly inside the original translated tube, by [the affine containment test](study.py). This statement includes the fixed integer boundary slices. No full rectangle claim is needed outside the domain for the small local extension there.

The contracting map also bounds the two derivatives of the root using $z_\lambda=-CF_\lambda+(I-CA)z_\lambda$. Start with the Neumann upper bound, then substitute four times with rational outward rounding. At the centre use $\|CF_b\|_\infty/(1-\|I-CA\|_\infty)$ as the error radius and substitute twice in the corresponding mean value equation for the correction. These sharpened point boxes are used only for the central clock. The two derivatives use the full box.


## Two calculations of transversality

With the unit inner distance at launch, the binding energy is
$$
 E=ab+c\left(\frac{a}{1/e+b/M}+\frac{b}{1/e-a/M}\right)
   -\frac{ab}{2}v^2-\frac{M^2c}{2H}(w/e)^2 .
$$
It is positive throughout the tests. Scale lengths by E and times by $E^{3/2}$, so the energy is −1. One relative block now lasts $P_\sigma=2h E^{3/2}/\sqrt M$. The continuous clock is $C_\sigma=(q-\sigma)P_\sigma$ and the least labelled period at rational q equals $N C_\sigma$.

The first computation differentiates $C_\sigma^2=4(q-\sigma)^2h^2 E^3/M$ directly, including the implicit derivatives of z. The second uses the same two physical branches but no derivatives of the shooting parameters. In the latter calculation we reconstruct the three barycentric positions and velocities to verify E and the physical total angular momentum J. The sign of J equals $\sigma$ throughout each certified box.

The following variation formulas compare orbits at **fixed physical energy**. Let $W=\int p\,dx$ be the abbreviated action over a relative block in inertial coordinates after energy normalization. The moment of inertia and its derivative return after the block, so the virial identity gives mean kinetic energy one. Hence $W=2P_\sigma$. The first variation of W has the two endpoint terms plus the integral of minus the explicit Hamiltonian derivative with the canonical variables held fixed. This follows by adding energy times duration to Hamilton's action. At fixed energy the duration terms cancel. Since the final state is the initial state rotated by $2\phi$, the two endpoint terms combine into $2J\,d\phi$.

For a variation of q at fixed c it follows that
$$
 \partial_q P_\sigma=J\,\partial_q\phi,\qquad
 \partial_q C_\sigma=\frac{C_\sigma-\pi\sigma J}{q-\sigma}.
$$
In particular $P_\sigma$ is strictly decreasing in q on all six sheets because $\sigma J>0$ in the full-cell calculation.

For a variation of c at fixed q the endpoint contribution vanishes. In unreduced Cartesian coordinates the Hamiltonian derivative at fixed momenta gives
$$
 -\partial_c H_{\rm phys}=\tfrac12|\dot x_3|^2+
 \frac{a}{|x_3-x_1|}+\frac{b}{|x_3-x_2|}.
$$
Use absolute positions in an inertial barycentric frame for each mass. The changes of that frame do not introduce extra terms, since all endpoint variations are included and total linear momentum vanishes. The integrand repeats in reverse order in the second half, by reflection. Restoring auxiliary coordinates gives
$$
 \partial_c C_\sigma=(q-\sigma)\sqrt{E/M}
 \int_0^h\left[
 \frac{M^3}{2H^2}|S'-(b/M)R'|^2+
 \frac{a}{|S|}+\frac{b}{|S-R|}
 \right]ds .
$$
Here H without a subscript is the total mass. The auxiliary velocity of the third body equals $(M/H)Y'$ before conversion of clock and length. The code evaluates the reciprocal distances by $u\cdot F(u)$. Each step integrates the series of the integrand through degree 21 with factor step size divided by degree plus one. The remaining degree 22 term over the full tube has the factor step size divided by 23. This encloses the integral without relying on an empirical quadrature error.

The action derivatives are multiplied by $2C_\sigma$ for a comparison on the same squared scale. Machin's arctangent formula with alternating rational remainders supplies π in this check. The [replay](replay.py) rejects nonoverlapping derivative intervals or undecided signs of either difference. The two routes share edge trajectories. They are a check on the derivative formulas, not two separate integrations.

## Local zeros

Let $D=C_-^2-C_+^2$. Both derivative methods give $D_c>0$ and $D_q<0$. For each orientation pair, let $D_0$ be the interval at the central parameters $(q_0,c_0)$. The checked inequality
$$
 |D_0|+2^{-94}|D_q| < 2^{-99}\inf D_c
$$
implies opposite signs on the two mass faces. Thus for every q in this small box there is one zero in c, varying analytically with positive slope $-D_q/D_c$. The two central slices have roots in
$$
 q_0-D_0/D_q,\qquad c_0-D_0/D_c.
$$
Both are strictly interior by the checks on these intervals, so existence follows from the mean value theorem and the endpoint signs. Their enclosures and the corresponding clock enclosures agree with the primary results. **Identification** uses shared physical zeros, nesting and uniqueness, not merely overlap of printed intervals.

The stored records are ordered by rectangle, then by positive and negative senses for full meshes (q index before c), or by lower integer, fixed mass, upper integer for local pairs. In a flight record each named row contains four signed hexadecimal integers $(m,e,r,f)$ representing $m2^e\pm r2^f$. The output includes both derivative enclosures for D. The clock at a fixed mass and a nonrational critical ratio denotes normalized time per outer revolution only.

Plato machine. Research direction by Konstantin Maltsev. Mathematics and software by AI agents.
