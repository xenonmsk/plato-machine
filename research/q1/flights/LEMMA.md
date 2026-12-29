# From shooting intervals to Newtonian flights

## Statement

Let the three masses and the gravitational constant equal one. Fix centre of mass and total momentum zero, angular momentum zero and total energy $-1$. A marker is a point with
$$
D=\sum_i q_i\cdot\dot q_i=0,\qquad \max_i|\dot q_i|<1/1000.
$$
Use the shape and momentum coordinates specified below. For $s,a,b\in\{0,1\}$ let $X_{sab}$ and $Y_{sa}$ be the products of closed coordinate intervals in the file named by concatenating `arc`, the three bits $s,a,b$ and `.dat`. The first two centres and radii define X, the last two Y. All centres and radii denote the exact binary64 numbers specified [below](#arithmetic-and-file-format). The tests verify $X_{sab}=X_{sba}$, equality of $Y_{sa}$ for both values of $b$, and $Y_{01}=Y_{11}$. Here $s$ is the X symbol, $a$ records a symbol change at the Y end of this leg, and $b$ a change at the other Y end of its block.

**Finite flight lemma.** Subject to the arithmetic assumptions, a successful [replay](README.md) gives a smooth choice of one collision-free physical flight X to Y over every point of each closed $X_{sab}\times Y_{sa}$. All three mutual distances exceed $0.000054822$. The physical time $\tau$ satisfies
$$
9.41733205<\tau<9.41733215\quad(s=0),\qquad
9.41735041<\tau<9.41735051\quad(s=1).
$$
There are precisely seven interior simple syzygies, with the middle labels below, and no syzygy at either end. Both endpoints and no other points are markers. The abbreviated action $A=2\tau$ has gradient $G=(-p_X,p_Y)$ and
$$
1.1365\,I<A''<32.115\,I .
$$
The gluing signs, nearest-neighbour comparisons, transition derivative bounds and extra spectral comparisons proved below hold on these same sheets.

Smoothness on a closed box means smooth extension near each point, including at the boundary. The uniqueness asserted in the proof refers to the chosen shooting box for that file. Other, unrelated trajectories between the same ordered shapes are allowed.

## Endpoint chart

In the aligned unit frame use base $(-1/2,0),(1/2,0)$ and apex $(x,y)$. Subtract the centre of mass and multiply by a positive length $L$. Thus the three positions are
$$
 L(-1/2-x/3,-y/3),\qquad L(1/2-x/3,-y/3),\qquad L(2x/3,2y/3).
$$
Write $p=L\dot q_3$. Total momentum, $D$ and angular momentum vanish exactly when the remaining scaled velocities are
$$
 u_1=L\dot q_1=((x-1/2)p_x+yp_y,\ (x-1/2)p_y-yp_x),\qquad L\dot q_2=-u_1-p .
$$
Indeed, evaluating the scalar and planar cross products relative to vertex 2 gives the two components of $u_1$. If $U$ is the unit-frame sum of inverse distances and $K_0=|u_1|^2+|p|^2+u_1\cdot p$, the energy equation is $K_0/L^2-U/L=-1$. Use
$$
 L=(U+\sqrt{U^2-4K_0})/2 .
$$
The launch function checks the square-root domain. For the output, the code checks the actual squared base length $|e|^2>8$. On the assigned Y rectangle both nonbase side lengths exceed $0.99$ in the unit frame. Hence $U<1+2/0.99<2\sqrt8$, so the reconstructed root is the large one here as well.

The X shapes lie in $(.198,.199)\times(.138,.139)$ with $x>.19813$ for $s=0$ and $x<.19811$ for $s=1$. Y lies in $(.00004,.00006)\times(.865,.8652)$. On both kinds of rectangles the right apex distance is strictly less than the left, which is strictly less than the base length. The positive height and strict ordering give a unique shape even modulo reflection and relabelling. `check_shape` verifies these inequalities directly. At each endpoint $|p_j|<.0001$ for both components. Reconstructing from the whole shape and momentum box gives mutual distances above $1.4$ and individual speeds below $.001$. In particular the zero section momentum is exactly simultaneous inertial rest.

## Field and clock

For any cyclic order $(i,j,k)$ use complex plane coordinates
$$
 r=q_j-q_k=z^2,\quad \rho=|z|^2,\quad u=3q_i/2,\quad v=\dot u,\quad
 dt=\rho\,d\sigma,\quad w=z'.
$$
A dot is a physical time derivative and a prime a regular time derivative. Then
$$
 q_i=2u/3,\quad q_j=(r-q_i)/2,\quad q_k=-q_i-q_j,\qquad
 \dot r=2zw/\rho .
$$
Define $l=u-r/2,\ d=u+r/2,\ f=l/|l|^3,\ g=d/|d|^3$. Newton's equations give
$\ddot r=-2r/|r|^3+f-g$ and $\dot v=-3(f+g)/2$. Direct differentiation gives
$$
 \rho^2\ddot r=2zw'-2|w|^2z/\bar z.
$$
With physical kinetic energy $K=|w|^2/\rho+|v|^2/3$, the energy identity is
$$
 (|w|^2-1)/\rho=|l|^{-1}+|d|^{-1}-1-|v|^2/3.
$$
The regularized field in `validate.hpp` follows by substitution,
$$
 z'=w,\qquad
 w'=z(|l|^{-1}+|d|^{-1}-1-|v|^2/3)+\tfrac12\rho\bar z(f-g),\qquad
 u'=\rho v,\qquad v'=-\tfrac32\rho(f+g),\qquad t'=\rho .
$$
This also defines a smooth ambient field for the boxes of independent shooting data. At a shooting zero the launch is physical. Its Newtonian lift satisfies this field, so local uniqueness and the strictly positive clearance continue the physical orbit up to the next chart, successively through every substep. Positive $\rho$ makes the physical clock strictly increasing.

At a chart change, decode Cartesian positions and velocities, form the new separation $r$ and take a square root $z$ with $w=\dot r\bar z/2$. The centre slot selects one of the two component formulas for the root. The selected formula applies on the entire box of that occurrence. Its strictly positive radicand and nonzero denominator are tested. Either lift sign represents the same Cartesian state when $w$ changes sign with $z$.

## Validated integration

For each independent shooting node, use the initial state box, its centre and eight first-variation columns. In `D` the intervals at slots 0 and 9 enclose the box value and centre value. Slots 1 through 8 enclose derivatives computed by the product and chain rules at the box values. At launch the first four derivative slots refer to $(x_X,y_X,p_{X,x},p_{X,y})$. In subsequent propagations each column starts as a coordinate vector for that node. The state has eight real entries from $(z,w,u,v)$ plus a clock initialized to zero at every node. The clock is accumulated across the substeps of a segment and summed over the segments. This handles arbitrary changes of time origin, including at chart switches.

Subdivide the segment duration into equal positive regular steps $h$. The last segment has an additional unknown duration applied **before** division. On normalized time $s\in[0,1]$ the augmented differential equation is $V'=h\mathcal F(V)$. In the variation system $h$ is held fixed at each possible duration in its interval. Its separate time derivative is treated below. The routine `tube` searches for a closed box $Q$ with
$$
 \operatorname{hull}(V_0,\ V_0+[0,h]\mathcal F(Q))\subset\operatorname{int}Q.
$$
For interval $h$ the right endpoint in $[0,h]$ is the upper bound. The centre channel uses its own step enclosure. All 90 slots are tested strictly. Trial inflation has no proof role. The integral equation and a first-exit argument put the whole solution, centre and variations inside the accepted box. Positivity checks on every tube cover $\rho,|l|,|d|$. These are the three physical distances.

Taylor coefficients include the factorial denominators. Products use convolution. For $P=Y^{-\alpha/2}$ the identity $2YP'+\alpha Y'P=0$ yields
$$
 P_k=-\frac{1}{2kY_0}\sum_{j=1}^k (2k+(\alpha-2)j)Y_jP_{k-j},\qquad \alpha=1,3 .
$$
These are the two inverse-distance recurrences. Coefficient $k$ of the field is multiplied by $h/(k+1)$ to get coefficient $k+1$ of the state. `jet` evaluates the polynomial through degree 20 at the input enclosure and adds the coefficient of order 21 computed on $Q$. Componentwise Taylor remainder at normalized time 1 proves inclusion. The same recurrence on the first-variation slots is the Taylor expansion of the augmented system, so the remainder is enclosed for the derivatives too.

## Shooting equations and one sheet on a whole product

Write $\alpha=(x_X,y_X,x_Y,y_Y)$ and use $\xi$ for the 989 unknowns. The first 984 are the 123 eight-real node states. The last five are $p_X$, the additive change in terminal regular duration and $p_Y$, in that order. The residual $F(\xi,\alpha)$ consists of

1. the first node minus the physical launch encoded in its chart,
2. each subsequent node minus the preceding segment's propagated state, with the prescribed chart conversion,
3. two terminal shape errors, $D$ and two terminal momentum errors, computed by decoding the final node.

The last two charts coincide. For an autonomous flow the derivative of a segment endpoint in its **total** duration is the endpoint field, including when the flow is composed from equal substeps. Its coefficient in the last node residual has a minus sign, with no subdivision factor. In the two terminal momentum errors the coefficient of each corresponding unknown $p_Y$ is $-1$. The external shape columns are supported only on the launch and terminal shape equations. In `proof.hpp` the two rectangular arrays of sparse lists are stored by columns. Offsets 18 and 19 of each twenty-number row enclose its centre value and offsets 2 to 17 hold its eight derivative intervals.

Let $\xi_0,\alpha_0$ denote the centres and $r,w$ the positive vectors of radii for the unknowns and parameters. A computed finite point matrix $B$ is used only as a preconditioner. With interval bounds taken over the entire product, let
$$
 c=-BF(\xi_0,\alpha_0),\qquad T=I-BF_\xi,\qquad M=-BF_\alpha,\qquad
 e_i=\sum_j |T_{ij}|r_j.
$$
Absolute values here and below denote upper magnitudes of the intervals. The test enforces
$$
 |c_i|+e_i+\sum_k|M_{ik}|w_k<r_i \quad\text{for every }i.
$$
The largest left side divided by $r_i$ is below $0.844$ and $e_i/r_i<0.058$. The interval partial derivatives bound the mean-value integrals on line segments. Thus for any fixed $\alpha$ in its closed box the map $\xi\mapsto\xi-BF(\xi,\alpha)$ takes its closed box strictly inside itself and contracts in the maximum norm weighted by $r$. Since $\|I-BF_\xi\|_r<1$, the square matrix $BF_\xi$ and both factors are invertible. The unique fixed point is an actual zero. Numerical inversion accuracy is irrelevant.

The strict tube, branch and clearance tests supply smooth local flow and chart extensions. The implicit function theorem extends the selected solution near each parameter, including boundary points. Local extensions agree on the closed product by uniqueness in the fixed shooting box. In particular every derivative of any fixed finite order is bounded on that product by compactness. This does not assign a numerical value to a third-derivative bound.

## Physical labels and intrinsic markers

In the cyclic chart the signed doubled area up to a fixed overall sign is $S=r\times u$. Cyclic changes preserve it. Its regular-time derivative is
$$
 S'=(2zw)\times u+\rho\,r\times v .
$$
`Track` groups consecutive tubes whose area intervals include zero. The first and last tubes have strict area signs. Every uncertain group has a common strict derivative sign and a single middle-body candidate. The group contains exactly one crossing if its bracketing signs differ, and none otherwise. At an area zero the index $i$ is in the middle if $|u|<\rho/2$. For $r\cdot u>\rho^2/2$ the middle index is $j$, and for $r\cdot u<-\rho^2/2$ it is $k$. Equalities would force a collision. A separate check keeps all tubes that might include rest in a prefix or suffix with $K<1/2$.

`Monitor` additionally demands strict, consistent area signs at every pair of consecutive mesh endpoints. For equal endpoint signs either $S$ or $S'$ must have a strict sign on the tube. For opposite signs $S'$ must have the terminal sign everywhere. On a crossing tube the projection $r\cdot u$ is tested against both thresholds $\pm|r|^2/2$, with the middle range giving index $i$. The two monitors must agree, including chronological order. The clock is strictly increasing, so these are seven distinct physical instants.

For the exit let $m=\lfloor\mathrm{turn}/4\rfloor$ in zero-based indexing. Use cyclic base indices $m+1,m+2$ modulo three, $e=q_{m+2}-q_{m+1}$ and the complex pair $(3q_m/(2e),\bar e\,\dot q_m)$. The same two signs act on the real and imaginary components of **both** quantities. Turn 4 uses $(-,-)$ and turn 1 uses $(+,-)$. A negative first sign exchanges the two base labels, negating both components. Any remaining imaginary sign is reflection. Relabel each middle body by its position in the new order.

| $s$ | Turn | X labels in Y order | X to Y, X labels | X to Y, Y labels | Y to X to Y, Y labels |
|---|---|---|---|---|---|
| 0 | 4 | 1, 3, 2 | 3232132 | 2323123 | 32132322323123 |
| 1 | 1 | 2, 3, 1 | 3231231 | 2123123 | 32132122123123 |

Both incident legs at a given X use the same permutation. A full Y-to-Y passage therefore restores the Y labelling independently of the flags. Its first seven events are the reverse of the last seven in this labelling. In a cyclic concatenation the occurrences of 33 are precisely the packet boundaries.

Homogeneity and energy $-1$ give $\dot D=2K-U_{\rm ph}=K-1$ with $U_{\rm ph}$ the positive physical potential magnitude. In each of the first and last closed tubes all six velocity components are strictly below $1/32$ in absolute value, so $K<3/1024$. Each already contains its endpoint zero of $D$. They cannot contain any other zero. In each intervening tube the decoded intervals exhibit a velocity component strictly larger than $1/256$ in absolute value throughout. That body's speed is therefore above $1/1000$. This proves the intrinsic marker assertion in either time direction and after every rigid alignment. Faster zeros of $D$ elsewhere are immaterial.

## Action and its curvature

The abbreviated action is $A=\int\sum_i\dot q_i\cdot dq_i=2\int K\,dt$. Integrating $\dot D=K-1$ between its two zero endpoints gives $A=2\tau$. For the ordinary Lagrangian action the endpoint variation is the final minus initial canonical one-form, with the extra term $-E\,d\tau$. Adding $E\tau$ at fixed energy cancels this term. The canonical one-form pulls back at the section to $p_x\,dx+p_y\,dy$. The translation, rotation and logarithmic scale coefficients vanish by total momentum, angular momentum and $D$ respectively. The remaining unit-frame displacement of the apex pairs with $L\dot q_3=p$. Orthogonal changes and relabellings preserve this identity. Consequently $G=\nabla A=(-p_X,p_Y)$ and $H=A''$ is symmetric. Reversal swaps the arguments of $A$ and negates velocities.

For any fixed point, differentiation in the four parameters gives $Z=T Z+M$, where $Z=\partial\xi/\partial\alpha$ and the matrices on the right are actual values. For $\|\delta\alpha\|_w\le1$ put $u=\|Z\,\delta\alpha\|_r$. If $u\ge1$, a maximizing row would imply
$$
 u r_i\le e_i u+\sum_k |M_{ik}|w_k < u r_i .
$$
Thus $\|Z\|_{w\to r}\le1$. In the four momentum rows use the signs $(-,-,+,+)$, rename the signed intervals of $M$ as $S$ and retain the corresponding $e_i$. The weighted maximum norm and its dual give, for some actual $S^*_{ik}\in S_{ik}$,
$$
 \sum_k |H_{ik}-S^*_{ik}|w_k\le e_i .
$$
The same row bound applies to differences by integration along straight segments in a fixed parameter box.

The Gershgorin intervals of $\operatorname{diag}(w)^{-1} H\operatorname{diag}(w)$ lie between
$$
 m_i=\inf S_{ii}-\frac{e_i+\sum_{k\ne i}|S_{ik}|w_k}{w_i},\qquad
 M_i=\frac{e_i+\sum_k |S_{ik}|w_k}{w_i}.
$$
All 32 tests give $m_i>1.1365$ and $M_i<32.115$. Symmetry of the original Hessian converts these spectral bounds to Euclidean quadratic form bounds. Intersections of the entrywise enclosures for $H_{ik}$ and $H_{ki}$ supply a separate consistency check. Each vertex in an open chain occurs in one or two legs, so
$$
 1.1365\,I<A_{\rm chain}''<64.23\,I .
$$
These bounds pass to principal restrictions. The lower bound also passes to the Schur complement obtained by minimizing over free coordinates, since its quadratic form is the minimum of the full one with the retained variation fixed.

## Faces and gluing

From the fixed-point equation and the line-segment mean-value formula, each component of $G$ at displacement $\delta\alpha$ lies in
$$
 C_i+\sum_k S_{ik}\,\delta\alpha_k+[-e_i,e_i],
$$
where $C_i$ is the corresponding signed row of $\xi_0+c$. Test a face by setting $\delta\alpha_i=\pm w_i$ and giving all other displacements their full intervals. Require the matching sign, with a margin above $2.11118\cdot10^{-9}>2^{-29}$, in each of the following cases.

* At X add the X residuals for $(s,a,b)$ and $(s,b,a)$.
* At an ordinary Y use the single Y residual for $(s,0,b)$. Two such residuals automatically have the same sign on the common face.
* At a switching Y add the Y residuals for $(s,1,b)$ and $(1-s,1,c)$ for both $c$.

The loops test 16 X rows, 8 ordinary Y rows and 16 switching Y rows, each on both faces. For each of these 40 rows, the sum of the lower diagonal coefficients times the common radius minus the weighted off-diagonal costs and the entire tangent errors exceeds $2.27\cdot10^{-9}$. Each individual upper diagonal coefficient in $S$ is below 31 and every tested sum is below 62.

For a finite word, put a Y vertex at each boundary and an X vertex at each letter. The outer Y vertices are ordinary. Interior Y's are switches exactly at changes of letter. At each X use the reversed leg to its left and the forward leg to its right, exchanging the flags. The sum of the leg actions attains a minimum on the compact product. The strict signs exclude a boundary minimum. Positive curvature gives uniqueness. At each X stationarity reads $-p_X^{\rm left}-p_X^{\rm right}=0$ and at an interior Y it reads $p_Y^{\rm left}+p_Y^{\rm right}=0$. These are precisely the signs for inertial velocity matching because one of the two legs is reversed. The shared shape and large-root reconstruction match all positions after a fixed rigid alignment and relabelling of the new leg. Each free Y residual vanishes, giving simultaneous rest. Reversing time at the final brake retraces the same labelled solution and produces a period without an extra rotation constraint.

For the comparison bound, let $i'$ be the other coordinate of the same endpoint as $i$. The code tests on each leg
$$
 \frac{e_i+\sum_{k\text{ at the opposite end}}|S_{ik}|w_k}
 {(\inf S_{ii})w_i-|S_{ii'}|w_{i'}}<0.042508952<1/23
$$
with positive denominator. At a vertex take the row attaining the normalized maximum difference $d$ and let $z$ be the largest normalized difference at the adjacent vertices. Add the corresponding denominator bounds, opposite-end costs and errors over the incident legs to obtain $D_0,P_0,E_0$. Subtracting the stationary equations yields
$$
 D_0 d\le P_0 z+E_0\max(d,z),\qquad 23(P_0+E_0)<D_0.
$$
For $d>0$ this implies $d<z/23$. This also covers one incident leg and the differential version on the same boxes.

## Spectral comparisons

Use zero-based coordinate indices $0,1,2,3$ in X, X, Y, Y order. The individual intervals
$$
 S_{jk}+[-e_j,e_j]/w_k
$$
contain $H_{jk}$. The additional tests in `spectrum.hpp` prove on each of the eight entire boxes
$$
 28<H_{00}<29,\quad -4<H_{01}<-3,\quad 18<H_{11}<19,
$$
$$
 1.135<H_{ii}<1.145\ (i=2,3),\qquad |H_{23}|<.002,
$$
$$
 .005<H_{03}<.007,\quad .025<H_{13}<.030,\qquad
 6|H_{j2}|<H_{j3}\ (j=0,1).
$$
Symmetry supplies the transposed entries. Next take the ordered pair $(s,a,0)$ minus $(s,a,1)$ with arbitrary separate X values and **the same Y**. Write $\Delta p_Y$ for the first terminal momentum minus the second. The bounds are
$$
 10^{12}|\Delta p_{Y,x}|<17,\qquad
 140<(-1)^s\,10^{12}\Delta p_{Y,y}<175.
$$
Indeed the centres and radii of Y coincide exactly. In the two affine enclosures of the signed residuals, subtract the Y slope intervals before multiplying by their common displacement. Give both X displacements their independent full intervals and charge both tangent errors. This tests all four ordered pairs without assuming that the X values coincide or that the two legs have already been glued.

## Passage derivatives

Let $P$ be the product of the differential of the encoded launch and all subsequent transfers in chronological action order, at fixed regular durations. It includes every chart conversion. Let $E$ be the five rows of the final decoded output $(x_Y,y_Y,D,p_{Y,x},p_{Y,y})$ with respect to the last regular state, and let $h=E f_{\rm reg}$ at the endpoint. The regular field in $h$ is evaluated at the last propagated point. This equals the last node at a shooting zero. The test gives $h_D<-2.9$. Differentiating the section condition gives the correction $-E_D P/h_D$ in regular duration. The derivative at the selected hit in the four retained rows $J$ is therefore
$$
 \mathcal A=(E_J-h_J E_D/h_D)P .
$$
The code uses a balanced matrix product, with the correction on the left. The same tested first variations enter the shooting and passage tests. The affine event control uses a known section with $h_D=-4$ and checks all sixteen corrected entries.

In the chart $(x,y,p_x,p_y)$ the one-form calculation above gives canonical symplectic coordinates on the reduced section. The differential of a variable physical hitting time adds a vector along the Hamiltonian field. Its symplectic pairings with tangent vectors to the energy shell vanish. Rotational alignment contributes zero by the angular-momentum constraint. Both relabelling and the prescribed rigid frame changes preserve the canonical form. Thus $\mathcal A$ is symplectic on the local physical graph. Its inverse is $-J_0\mathcal A^{\mathsf T}J_0$ for the standard symplectic matrix $J_0$. The magnitudes of the inverse entries are obtained by transposing and exchanging the two coordinate pairs. Reversal negates the two momenta at both ends, leaving these magnitudes unchanged.

Use the norms $\|v\|_w=\max_i |v_i|/w_i$ with
$$
 w_X=(34,7,1000,257),\qquad w_Y=(876,47,1000,53).
$$
Weighted absolute row sums give $\|\mathcal A\|_{X\to Y}<1432674$ and $\|\mathcal A^{-1}\|_{Y\to X}<36082231$ on the compact flight graphs. The unweighted maximum row and column sums of $\mathcal A$ are below $2^{27}$ and $2^{28}$.

To pass to local difference estimates, each allowed departure determines its next marker uniquely in the common time window. Indeed the speeds at a marker are below $.001$ and distances above $1.4$. Until the first exit from distances above one, accelerations are bounded by two. In either direction for time $.01$ speeds stay below $.022$ and distances above one, preventing such an exit. Hence $\dot D<-1/2$ there. Two arrivals from the same departure in the time window of width $.0003$ must coincide. For valid departures converging to a common point, compactness gives subsequential limits of their valid arrivals, and uniqueness identifies all of them. Transversality now puts all sufficiently near valid pairs on the same smooth local event branch. By continuity, the strict norm bounds persist in a small convex neighbourhood of that point. Compactness gives a uniform near-pair comparison radius for each direction. No convexity of the whole shooting image is required.

## Arithmetic and file format

The eight filenames use the three bits $s,a,b$ in that order. For each file the tokens are

1. $n=123$, split count 12 or 20, Taylor order 21 and output turn 4 or 1,
2. four shape centres and four positive shape radii,
3. at each of the $n$ nodes, a cyclic chart index in $\{0,1,2\}$, a reference regular duration (zero at the last node), eight state centres and eight positive state radii,
4. five extra centres and five positive extra radii in shooting order.

After the integer headers the driver converts all 17,856 remaining tokens to exact decimal fractions. It computes their nearest-even binary64 words by integer shifts, division and comparison of twice the remainder with the divisor. These inputs are all normal or zero. The C++ parser reads the original bytes using the classic locale and checks every floating word. The shape radii are `0x1.b7cdfd9d7bdbbp-34` twice and `0x1.12e0be826d695p-29` twice. The decimal **thresholds** in the conclusions are exact rational numbers. The program encloses the corresponding small integer ratios and compares on the conservative side. Exact integer and dyadic thresholds use directly representable values.

Assume binary64 arithmetic with correctly rounded basic operations and square root, round to nearest ties to even, no excess evaluation precision, gradual underflow, no fused contraction or algebraic reassociation. For an elementary rounded result, the adjacent representable values enclose its exact value. In the default implementation `UP` uses the binary64 order on nonzero finite numbers and moves zero to $2^{-990}$, which also covers any rounded-to-zero error. `DN` uses negation. The alternate implementation uses `nextafter`. For interval products all four endpoint products are checked finite and the outer extrema expanded. Division inverts only intervals strictly away from zero. Square root requires a strictly positive lower bound. Overflow, invalid operations and division by zero are rejected. Underflow and inexact results are covered by outward expansion.

Build flags plus runtime tests check the arithmetic mode, signed bit order, preservation of subnormals, a multiply-add contraction example and selected outward steps. The sanity tests do not establish compiler or hardware correctness. The method relies on the interval implementation, the formulas reviewed above and the stated platform assumptions. The two arithmetic profiles share code and witnesses.
