# A parameter interval of periodic motions

For three unit masses, $G=1$, centre of mass at rest and $E=-1$, consider coprime integers $p>0$, $0<|n|\le p/256$. Write $r=n/p$. The following computer-assisted argument gives a collision-free planar solution with pair windings $(p,n,n)$, least labelled period $T$ and virial thickness $k$ satisfying
$$
 0.96 < 2T/(\pi p) < 1.11,\qquad k < 6 r^2 \le 3/32768 .
$$
Uniqueness is local to one normalized symmetric shooting problem. This supplies upper bounds on attainable thickness. There is no lower bound here on the minimum over competitors.

## Regular coordinates

Use the [Jacobi equations and reflections](design.md). Set $d^3=2r^2/3$, $\varepsilon=d M$, $w=rW$, $h=\pi/(2(1-r))+\tau$, $\phi=\pi r/(2(1-r))$. The unknowns $(v,W,M,\tau)$ have centre $(1,1,1,0)$ and component radii $(2^{-13},2^{-5},2^{-5},2^{-11})$. Allow **independent** $|r|\le1/256$, $|d|\le23/1024$. This contains the physical curve. Write
$$
 Y=(a_0,r b_0),\quad Y'=(r^2 a_1,r b_1),\quad
 S=F(Y-\varepsilon X/2)+F(Y+\varepsilon X/2).
$$
The outer equations used by the worker are
$$
 a_0'=r^2 a_1,\quad b_0'=b_1,\quad
 a_1'=-M^3 S_x/2,\quad b_1'=-rM^3 S_y/2 .
$$
Their initial data are $(1,0,0,W)$. They follow on the physical curve by cancelling powers of r. Off that curve these equations define an auxiliary family. At zero this is a regular limit only.

For $c=\cos\phi$, $s=\sin\phi$, $l=\sin\phi/r$ by continuous extension, use the four endpoint residuals
$$
 cX_x+sX_y,\quad cX'_y-sX'_x,\quad c b_0-l a_0,\quad c a_1+l b_1 .
$$
The outer residuals are the usual projections divided by r and $r^2$, respectively. The formula $l=\pi\,\mathrm{sinc}(\phi)/(2(1-r))$ uses unnormalized sinc. The bounds $|\sin x|\le|x|$, $|1-\cos x|\le x^2/2$, $|1-\mathrm{sinc}(x)|\le x^2/6$ suffice.

## One contraction

[The worker](family.cpp) advances to $\pi/2$ in 48 steps with the [shared Taylor recurrence](jacobi.hpp) at 192 bits. Its final tube covers both time directions up to $\sup|\phi|+2^{-11}$. The time column of the Jacobian differentiates at **fixed** angle. To bound the first two residuals at the box centre more tightly, move angle and time together from $(0,\pi/2)$ to $(\phi,\pi/2+\phi)$. The additional angular derivatives are $X\cdot e_\phi^\perp$ and $-X'\cdot e_\phi$. The tube and trigonometric bounds include every intermediate argument.

For residual F, centre z, derivative enclosure J on the whole box and dyadic preconditioner C, the [rational check](slab.py) evaluates
$$
 q_i=\left(|(C F(z))_i|+\sum_j |(I-CJ)_{ij}| R_j\right)/R_i
$$
with the component radii $R_i$. [Stored enclosures](sample/slab.txt) give upper bounds 0.4737471, 0.3317348, 0.7621553 and 0.1882593. Thus $x\mapsto x-CF(x)$ maps the closed box strictly into itself and contracts in the weighted maximum norm. The norm bound implies invertibility of CJ and hence of C. The fixed point is the unique zero in this box for each parameter pair. The analytic implicit function theorem glues the local solutions by uniqueness. Periodicity is asserted only for rational ratios. Point certificates are identified by strict containment of the transformed coordinates, using cubes for the comparison with d.

On every closed tube, with $a=0.979$, $b=1.021$, the distances $R=|X|$ and $|Y+\lambda\varepsilon X|$ for $|\lambda|\le1/2$ lie in $(a,b)$ by the triangle and reverse triangle inequalities. Both the angular rate of X and the rate of Y divided by r are positive. X advances faster than Y. Absolute angular increments over the flight are bounded by 3 and 1.5. These bounds and the final projections fix the lifts to $\pi/2+\phi$ and $\phi$. Reflection and exchange give the full motion as in [the construction](design.md). Inner rotation excludes a simultaneous stop. Coprimality excludes multiple traversal because a shorter fundamental period would force a common divisor of the windings.

## Time and scale

In initial-length units $(1+2\varepsilon)/b<U<(1+2\varepsilon)/a$. Binding energy $B=-E_{\rm initial}$ is positive by the initial kinetic bound $v^2/2+dW^2/M^2<1$. The periodic virial identity gives $2B=\langle U\rangle$. Multiply lengths by B and times by $B^{3/2}$ to give energy −1. Thus
$$
 \frac{2T}{\pi p}=\frac{2(1-r)h}{\pi}(2B)^{3/2},
 \qquad k=\max_s|2B/U(s)-1| .
$$
[The checker](slab.py) verifies the period inequalities by squaring positive quantities, using $\varepsilon\le(23/1024)(33/32)$ and a rational enclosure of $\pi$. The extreme distance bounds alone give $k<0.043$. A smaller, quadratic bound follows from both endpoint conditions.

## A radial estimate using the two ends

Let $H=1.58$, $\eta=0.01$, $g=(2/3)(33/32)^3$ and $e_*=(23/1024)(33/32)$. Thus $h<H$, $|h-\pi/2|<\eta$, $\varepsilon^3\le g r^2$. The tidal acceleration f in $X''=-F(X)+f$ satisfies
$$
 |f|\le A r^2,\quad A=g b/a^3,
 \qquad |L'|\le D r^2,\quad L=X\wedge X',\quad D=bA.
$$
Indeed $\|DF\|\le 2/a^3$ along the entire segment between the two external arguments. Hence $|L|\le L_*=1+2^{-13}+HD/256^2$. If c is the midpoint of the range of $L^2$ over the flight, then $|L^2-c|\le L_*HD r^2$.

Put $u=R-c$. Because $R''=(L^2-R)/R^3+\hat X\cdot f$, we have
$$
 u''+u=(1-R^{-3})u+(L^2-c)R^{-3}+\hat X\cdot f,\qquad u'(0)=u'(h)=0 .
$$
The inverse kernel is $\cos(\min(t,s))\cos(h-\max(t,s))/\sin h$. Its derivative jump is one and each row integrates to one. On either side of $s=t$ a negative product is possible only on a set of length at most $\eta$, with the negative factor of magnitude at most $\eta$. Consequently the row integral of the absolute value is at most $K=1+4\eta^2/(1-\eta^2/2)$. Set $\alpha=\max(a^{-3}-1,1-b^{-3})$. Absorbing $K\alpha<1$ gives
$$
 \|u\|_\infty\le Z r^2,\qquad
 Z=\frac{K(A+L_*HD/a^3)}{1-K\alpha}<2.32 .
$$

For $\rho=|Y|$, the nonnegative centrifugal term gives $\rho''\ge-M_* r^2$ with $M_*=3g/(2a^2)$. Both endpoint derivatives vanish, so $-M_*r^2t\le\rho'(t)\le M_*r^2(h-t)$. Integrating on any subinterval gives $\operatorname{osc}\rho\le M_*H^2r^2/2$. The linear terms in the two external potentials cancel. The Hessian norm of inverse distance is at most $2/a^3$ along the same segment. The external contribution therefore differs from $2\varepsilon/\rho$ by at most $\varepsilon^3 b^2/(2a^3)$. Combining the three estimates yields
$$
 k\le b\,\operatorname{osc} U
 \le b\left(2Z/a^2+e_*M_*H^2/a^2+gb^2/a^3\right)r^2
 < 5.84\,r^2 .
$$
Taking 6 gives the simpler stated bound. The constants are checked with fractions in **radial_bound**. The differential identities and estimates are a written proof, subject to mathematical review.

## Counting distinct windings

For a time cap of 10,000, take $p\le5735$. Among $1\le n\le\lfloor p/256\rfloor$ the gcd test gives 39,026 coprime positive pairs. Both signs of n are allowed. Even after relabelling there are at least **78,052** distinct winding triples up to permutation. Distinguishing the three choices of the close pair gives **234,156** labelled triples. The convention $p>0$ already removes a common sign reversal. The unique large component determines p. The sign of the smaller pair relative to it remains invariant. This count uses inertial windings, with no quotient by time-dependent rotation or central braid twists. These are lower bounds from one parameter proof, without individual numerical searches for the counted orbits.

## Applying two caps

For any $0<\kappa\le1$ and time cap L, put $P=\lfloor2L/(1.11\pi)\rfloor$ and $w=\min(1/256,\sqrt{\kappa/6})$. For a fixed labelled inner pair, a finite lower bound on the number of winding types in the annulus is
$$
 2\sum_{p=1}^{P}\sum_{n=1}^{\lfloor wp\rfloor}[\gcd(p,n)=1] .
$$
The factor 2 includes both signs. The implementation uses the upper endpoint for $\pi$ and may choose a smaller P. For L = 10,000 and $\kappa=10^{-6}$ this gives 7,410 types. With the time cap removed even n = 1 gives infinitely many p for every positive thickness.

There is also a growth bound without a numerical enumeration. At fixed positive $\kappa$, the sum without coprimality and including both signs is $wP^2+O(P)$. By inclusion and exclusion over common divisors, the leading factor is multiplied by $\sum_{j\ge1}\mu(j)/j^2=6/\pi^2$, using the Möbius function. Truncating at P costs $O(P)$ and the rounding terms total $O(P\log(2P))$. For the number N of realized winding types with that fixed pair this implies
$$
 \liminf_{L\to\infty} N(\kappa,L)/L^2 \ \ge\ 24w/(1.11^2\pi^4).
$$
This is a one-sided estimate for the validated subset. The coefficient uses only the uniform constants, independent of the limiting coefficient in [the analytic calculation](branch.md).

Plato machine. Research direction by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents.
