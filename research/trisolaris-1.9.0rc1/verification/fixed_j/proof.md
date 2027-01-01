# From perpendicular return to a mass-dependent rotation

## The regular boundary equations

Work in the barycentric plane with $G=1$, masses $(1,1,m)$, $0<m\le13/80$. In time $s=\sqrt2\,t$ put
$$
 X=q_2-q_1,\quad Y=e(q_3-(q_1+q_2)/2),\quad \alpha=m/(2+m).
$$
Start with $X=Y=(1,0)$, $X'=(0,v)$, $Y'=(0,w)$. At this initial scale the angular momentum divided by $\sqrt2$ is $v/2+2\alpha w/e^2$. Fix it to zero by writing
$$
 e=8m^2 q/(2+m),\qquad w=-\lambda v,\qquad
 \lambda=e^2/(4\alpha)=2mq e .
$$
Here q is an unknown scale factor. It does not count events or turns. Use the unknowns $(v,q,h)$ on the closed box
$$
 \mathcal B=[299/300,301/300]\times[3/4,5/4]\times[3/2,79/50].
$$
The picture is collinear at the initial instant with nonzero tangential speeds. Define $F(x)=x/|x|^3$ and $F_\pm=F(Y\pm eX/2)$. With $Y=(1+e^3 a,\lambda b)$ the equations in [the worker](inverse.cpp) are
$$
 X''=-F(X)+\tfrac12me^2(F_--F_+),\qquad
 a''=-\tfrac{2+m}{4}(F_-+F_+)_x,\qquad
 b''=-me(F_-+F_+)_y,
$$
where $(a,b,a',b')(0)=(0,0,0,-v)$. Indeed $Y''=-(2+m)e^3(F_-+F_+)/4$ by subtraction of the Newtonian accelerations, and $(2+m)e^3/(4\lambda)=me$. The scaled equations extend regularly to $m=0$. No physical orbit at this endpoint is asserted.

At time h the three residuals are
$$
 f=(X\cdot Y,\ X\cdot X',\ (1+e^3a)a'+(2+m)qbb'/2).
$$
The last entry is $Y\cdot Y'/e^3$. Hence the vectors are perpendicular and both velocities are tangential at a zero. No frequency, period or analytic series is supplied to the solver.

## Interval verification

The [native implementation](inverse.cpp) propagates the eight state components and derivatives with respect to $v,q,m$ at fixed time. The h column is obtained by differentiating the endpoint expressions along the field. Parameters v and q are independent when taking the m partial. In the jet arrays these are columns 0, 1 and 2. In the stored matrix D column 2 is instead the h partial. The separate vector M contains the m partials. The native record contains exact dyadic centres and radii in hexadecimal. [The audit](verify.py) converts these to fractions and checks the bounds below.

Each step of length l obtains a closed tube Z by verifying strict inclusion of $Z_0+[0,l]\,G(Z)$ in Z, with G the augmented field. This bounds the trajectory throughout the step, as the field is smooth there. The Taylor coefficients include step powers and reciprocal factorials. For squared distance D and inverse cube W the scalar recurrence is $2DW'+3D'W=0$, differentiated also in the three initial parameters. Coefficients through order N−1 are evaluated on the initial enclosure. Order N evaluated on the tube provides a componentwise Lagrange remainder bound. The final time interval is covered using the midpoint flight followed by a two-sided tube of the half-width. Approximate Newton iterations only choose trial centres.

A wide evaluation at 42 steps, N = 13, encloses the entire box and $0\le m\le13/80$. For its dyadic preconditioner C, the weighted row norm of $I-CD$ is less than 0.86 using weights $(1,13/2,9/4)$. For fixed m, two zeros in the box would give a nonzero difference preserved by the mean of these strict contractions, which is impossible. This argument proves injectivity without requiring the entire box to map into itself.

For existence use 24 equal closed mass bands. In each, a dyadic trial centre z has box radii $R=(1/2000,1/50,1/200)$. The centre residual $f_0$ at the midpoint mass uses 30 steps and N = 13. The derivatives on the whole box and mass band use 32 steps and N = 13. Each local box lies strictly in $\mathcal B$. With $\delta_m$ the mass half-width and absolute upper endpoints throughout, all three quantities
$$
 \frac{|(Cf_0)_i|+\delta_m |(CM)_i|+\sum_j |(I-CD)_{ij}|R_j}{R_i}
$$
are below 0.69. This follows computationally from the stored interval enclosures. It implies a strict contraction mapping the local box into itself at each fixed mass, since the m variation is bounded by the mean value theorem. Invertibility of CD implies C is invertible, so a fixed point gives a zero. The implicit function theorem and uniqueness on the large box glue the solutions over the whole mass interval. Point inputs use the same check with zero mass radius and smaller local boxes. The more precise $m=1/8$ flight uses 224 steps, N = 22 and radius $2^{-142}$. Its [second mesh](repeat.txt) uses 140 steps and radius $2^{-128}$. Both solutions are in the large uniqueness box.

## Geometry and labelled time

For each initial box the flight checks positive scaled clearance, the lower bound coming from $|X|$ and $|Y|-e|X|/2$. To fix the angle lifts, the rates of X and Y are
$$
 \xi=\frac{X\wedge X'}{|X|^2},\qquad
 \lambda \eta=\lambda\frac{Y_x b'-e^3 b a'}{|Y|^2}.
$$
The worker checks $\xi>0,\eta<0,h\xi<3,h|\lambda\eta|<1$ on each tube. At the endpoint it checks $Y_x>0$ and $Y\wedge X>0$. Thus $\phi=\arg Y(h)\in(-1,0)$ and $\arg X(h)=\phi+\pi/2$. Define $\rho=-2\phi/\pi$ in turns. The initial reversor reflects in the initial line, while the endpoint reversor reflects in the line of Y and exchanges the identical inner bodies. Both reverse velocities. Their composition advances time by $2h$ and maps $(X,Y)$ to $(-R_{2\phi}X,R_{2\phi}Y)$ with the corresponding velocity transformation. Consequently $4h$ advances the state by a common rotation through $4\phi=-2\pi\rho$.

The relative argument $\arg X-\arg Y$ is strictly increasing, first by $\pi/2$ on a quarter and then by $2\pi$ per full relative cycle. This uses the reversors on the whole arc. Thus the only possible labelled physical periods are integer multiples of the relative cycle length. A rational $\rho=k/d$ in lowest terms gives least labelled period d cycles. The outer pair directions have the winding of Y by homotopy along the closed, collision-free segment $Y\pm t e X/2$ for $0\le t\le1$. The triple is $(d-k,-k,-k)$.

For the physical units set
$$
 B=1+\frac{me}{1-e/2}+\frac{me}{1+e/2}-v^2/2-2\alpha(2mqv)^2,\qquad
 P=4h B^{3/2}/\sqrt2 .
$$
B is the binding energy from the two reduced kinetic terms, positive even using the wide box. In fact $v<1.01$, $2mqv<0.42$, $2\alpha<0.16$. Multiplying lengths by B and physical times by $B^{3/2}$ gives energy −1 and relative period P. The velocities are divided by $\sqrt B$. All rotations and times in the tables use this convention.

## The rotation function and aperiodic motions

The derivative of $z=(v,q,h)$ with respect to mass solves $z'=-CM+(I-CD)z'$. Interval evaluation proves that this affine map sends the box with radii $(1/5,1,2)$ about zero strictly into itself. Its unique fixed point gives the derivative. Three more interval iterations refine that enclosure. Use
$$
 S=-16q^2 b(h)/((2+m)Y_x(h)),\qquad
 \tan(-\phi)=m^3 S,\qquad
 \rho'(m)/m^2=\frac{2(3S+mS')}{\pi(1+m^6 S^2)} .
$$
The four partial derivatives of S in order $v,q,h,m$ are recorded as A0 through A3. Use the chain rule $S'=S_m+S_z z'$ on each band. The resulting rational bounds lie strictly between 18 and 26. At zero mass the solution is $(1,1,\pi/2)$, with $X=(\cos s,\sin s)$, $a=-s^2/2$, $b=-s$, so $S\to4\pi$ and $\rho(m)/m^3\to8$.

The rotation is a strictly increasing continuous function of mass. Rational values therefore select a countable dense set of masses and each value has at most one mass. For example [the point bounds](results.json) straddle $\sqrt2/100$ strictly between $m=1/10$ and $1/8$. This specifies an exact irrational rotation at a unique implicitly defined mass. It does not establish irrational rotation at any particular rational mass.

For fixed m let $\Gamma(t)$ denote the labelled normalized trajectory. The map
$$
 (s,\theta)\mapsto R_{\theta+2\pi\rho s/P}\Gamma(s),
 \qquad s\bmod P,\quad \theta\bmod 2\pi
$$
is well defined by the relative return identity. The strictly increasing relative argument recovers the first coordinate smoothly and the angle of X recovers the second. Hence this is an embedded invariant two-torus with linear dynamics $(1,-2\pi\rho/P)$. For irrational rotation the trajectory is dense on it. This is a symmetry construction, with no conclusion about surrounding motions.

## Agreement with the prescribed winding family

Use $r=n/p$ from [the mass-domain proof](../hierarchy/README.md). For zero total angular momentum the outer initial speed must be negative, hence $r<0$ and $|r|=\rho/(1-\rho)$. That proof uses coordinates $v,W,M,\tau$ with $w=rW$, $e^3=M^3(1-\alpha)r^2$ and $h=\pi/(2(1-r))+\tau$. They have radii $(214,1830,3280,350)/65536$ about $(1,1,1,0)$.

A cancelling mass satisfies
$$
 \frac{m^3}{4(2+m)|r|}=\left(\frac{vM^2}{4W}\right)^3 .
$$
The left side increases with m. At $m=13/80$ and $|r|=1/48$ it already exceeds the upper bound on the right. Hence all such masses lie strictly below our upper limit. Also $q=W^2/(v^2 M^3)$ by eliminating r at zero momentum. The verifier checks that v, q and h then lie in $\mathcal B$. Thus every zero from that prior family must be the solution selected here. Conversely the [previous mass bracket](../annulus_check/zero.md) gives at least one such mass for each prescribed negative rational r in range. By strict monotonicity there is exactly one. The endpoint $r=-1/48$ has $\rho=1/49$. Its [earlier receipt](../hierarchy/sample/zero.json) gives the threshold mass in the report. The present proof of uniqueness is independent of that receipt.

For each fixed-mass launch the verifier also transforms its small solution box back into $v,W,M,\tau$, comparing cubes for M. The flag **covered_by_hierarchy** requires strict containment and the slope bound. It holds through $9/64$ in the eleven-point table. At $1/7$ and $13/80$ the slope is outside the previous range. The threshold statement concerns the prior family only.

## Arithmetic exclusion and inverse tolerances

Find reduced fractions $a/b<c/d$ with $bc-ad=1$ strictly bracketing the closed enclosure for $\rho$. Every rational strictly between them is a positive integer combination of their primitive numerator-denominator vectors, by inverting the unimodular matrix. Its denominator is therefore at least $b+d$. Equality requires the unique mediant. The verifier obtains a bracket by accelerated mediant steps and checks both the determinant and the strict inequalities in rational arithmetic. For a fixed mass this excludes relative windings through $b+d-1$. The floor strictly below $(b+d)P_{\min}$ gives a physical time exclusion. Applying the same argument to $|r|$ gives a separate lower bound on the inner winding. The mere presence of the mediant in an uncertainty enclosure does not prove the true rotation rational.

For each of six closed mass windows $[1/8-\Delta,1/8+\Delta]$, take the outermost bounds on the two endpoint rotations and compute one such bracket. In these cases the mediant lies strictly **between the inner endpoints** of the two rotation enclosures. Continuity and strict increase now prove attainment at exactly one interior mass. Bound P throughout the mass window by enlarging the point box at $1/8$ by $\Delta(1/5,1,2)$ using the implicit derivative estimate. The computation verifies
$$
 (b+d)P_{\max}<(b+d+1)P_{\min}.
$$
Thus the smallest possible relative winding also gives the shortest physical period in this window. The tests bound the transformed variables throughout each window to confirm that these motions belong to the earlier domain as well.

For windows of positive width the number of primitive types of relative winding at most D is a count of reduced fractions. For $0<x<1$ define
$$
 F(D,x)=\sum_{j=1}^D \mu_{\rm M}(j)
   \sum_{i=1}^{\lfloor D/j\rfloor}\lfloor ix\rfloor ,
$$
with the arithmetic Möbius function. Inclusion and exclusion by the common divisor gives the number up to and including x. In [the counting implementation](count.py) the inner sum uses Euclidean recursion. Equal values of $\lfloor D/j\rfloor$ are grouped by the summatory Möbius identity $\sum_{j=1}^D M(\lfloor D/j\rfloor)=1$. Both rotation endpoints of the $[1/16,1/8]$ example strictly exclude rational hits at the requested caps by the determinant test. Thus subtraction gives exact counts. The [general query](query.py) keeps both lower and upper counts whenever endpoint decisions could matter.
