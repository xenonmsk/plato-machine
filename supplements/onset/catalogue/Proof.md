# Periodicity and an exit certificate on a fixed external list

We use the planar Newtonian equations for unit masses with gravitational constant one. Positions and velocities sum to zero. Write $U=\sum_{i<j}|q_i-q_j|^{-1}$ and $H=U-\tfrac12\sum_i|v_i|^2$. For $H>0$, normalization to energy $-1$ sends $(q,v,t)$ to $(Hq,v/\sqrt{H},H^{3/2}t)$. The deviation at a physical instant before normalization is therefore $|2H/U-1|$.

**Theorem.** For every row of [the list](targets.json) there is a zero-angular-momentum periodic solution with all six displayed launch fields within $10^{-15}$ of those printed. After normalization its least labelled period, also least among labelled returns up to a proper rotation, is within $10^{-12}$ of the listed period. Its unreduced middle-label sequence over a half-open period is the supplied word. These 22 solutions are inequivalent even allowing relabelling, isometry, phase shift, reversal and Newtonian rescaling. All have thickness strictly larger than $0.5061748259$.

The proof has two parts. A boundary value problem locates each periodic orbit. An independent initial value calculation bounds the deviation for every launch in the indicated six-coordinate box, whether periodic or not.

## 1. Launch section and intermediate states

Read a row of [half.in](half.in) as the index followed by $a,b,u,v,c,t,N,d,p,q$, an integration profile and a symmetry code. The nominal period is $t$. Use initial abscissae $(a,b,-a-b)$ on the horizontal line and velocity columns

$$
 (u,v,-u-v), \qquad ((a+2b)c,-(2a+b)c,(a-b)c).
$$

The angular momentum vanishes identically. Fix $a\ne0$. For codes F and T vary $b,u,v,c$ independently through radii $2^{-p}$. For R impose $b=-a$, $v=u$ and vary only $u,c$. These are the dimensions of the shooting boxes, not an assertion that all orbital motions have these symmetries.

Put $r=q_1-q_3$, $s=q_2-q_3$. The phase $Y=(r,s,\dot r,\dot s)$ determines the three positions and velocities in the centre-of-mass frame. Split a half-period into $N$ pieces, all with nominal time $t/(2N)$. Allow a time correction of absolute value at most $2^{-q}$ on the last piece only. At every internal join use eight new variables centred at the recorded dyadic start with radius $2^{-d}$. Require equality of all eight coordinates of each previous endpoint and the next start.

For this list $p=58,d=53,q=50$. The energy calculation on the full starting box gives $|H-1|<10^{-15}$. The normalized full period is enclosed by multiplying $[t-2^{1-q},t+2^{1-q}]$ by $H^{3/2}$. The [integer check](integer_check.py) compares squares of positive quantities, so no numerical square root enters the period test.

## 2. Matching the final phase

For F use the identity permutation. For T exchange labels 1 and 2, which interchanges $r$ and $s$ and their velocities. Let $Y_0$ be the resulting permuted initial phase. At the final time require equality of the following five quantities to their values on $Y_0$.

$$
 \Phi(Y)=(r\wedge s,\ |r|^2,\ r\cdot s,\ r\cdot\dot r,\ r\cdot\dot s).
$$

The first is zero. The next two fix the collinear configuration up to an orthogonal map. The last two fix the longitudinal velocities relative to $r$. In the transverse velocity space the zero-sum and angular momentum constraints leave one dimension. The energy fixes the magnitude there. The sign of the area derivative distinguishes the two choices because the crossing is transverse. The final sign is opposite to the initial one for F, and the same for T, accounting for the sign change due to the permutation. Thus the final phase is the image of the initial phase under the chosen permutation and a common orientation-reversing isometry fixing the origin. That isometry is a reflection in two dimensions. It commutes with the permutation and their product squares to the identity. Equivariance and uniqueness give an inertial period twice the computed duration.

For R the initial phase is fixed by the time reverser that negates positions and exchanges labels 1 and 2, with velocities exchanged but not negated. At the final time require

$$
 r+s=0,\qquad (r-s)\cdot(\dot r-\dot s)=0 .
$$

Since the centre of mass is fixed, the first condition gives $q_3=0$ and $q_1=-q_2$. Zero angular momentum gives the vanishing wedge of the two differences in the second condition. As $r\ne s$, the velocities of bodies 1 and 2 agree. This is the same fixed set as at launch. Reversibility at both ends gives an inertial period twice the duration.

## 3. Existence and arithmetic

Scale all free coordinates to the closed unit cube. Let $F$ now denote the vector of all matching residuals, in the order of the joins followed by the terminal equations. There are $8(N-1)$ internal equations and either five or three terminal equations. The additional variables are the launch parameters and one duration. Thus the matrix is square.

The [flow records](halves-data/) contain the starting centre, propagated central point and eight columns enclosing the fixed-time derivative on each starting box. The first state encloses the nonlinear launch, including the products involving $c$. The starting time of an autonomous segment is irrelevant. The terminal state and its vector field are enclosed on the full time correction interval. If the time radius is $h$ and the field derivative bound is $L$, the correction to each variational column is bounded by $2hL$ times its norm since $hL<1/2$. This supplies the time-dependent state columns. The variable-duration column is the field itself.

[The driver](halves.cpp) uses the Cartesian Taylor and variational enclosures of the [reference kernel](../../annulus-witnesses/verification/arb_euler/flow.hpp). Each step encloses its full flow tube and stays away from all collisions. Floating point selects a step proposal only. The method propagates short independent segments and matches their endpoints. The data are regenerated by [repeat.sh](repeat.sh). Each scalar record consists of signed hexadecimal integers $m,e,r,s$ describing the interval with midpoint $m2^e$ and radius $r2^s$.

Given the box enclosure $A$ of the scaled derivative and a fixed approximate inverse $C$ of its midpoint, the sufficient test is

$$
 \|CF(0)\|_\infty+\|I-CA\|_\infty<1.
$$

It makes $x\mapsto x-CF(x)$ a strict contraction into the unit cube. The second norm alone also implies nonsingularity of $C$. Its unique fixed point therefore solves the original equations, with no phase reset at a join. This is uniqueness in the shooting box only.

The [first test](validate.py) uses Arb and takes upper endpoints before comparing bounds. The [second test](integer_check.py) constructs directional derivatives, uses outward dyadic bounds at scale $2^{320}$ and verifies a proposed integer preconditioner at scale $2^{160}$. Across this list the latter gives a largest sum below 0.026760. Both tests take the archived flow enclosure as input.

## 4. Every crossing, including the seam

The signed area is proportional to $r\wedge s$. A tube that can contain zero must have a derivative interval separated from zero. The signs at the two ends of the step therefore decide whether it contains a crossing. At a crossing the longest side must be strictly separated from both others. Its opposite vertex supplies the middle label. The initial event is counted once. All internal joins are off the collinear set. On the final short interval, including the variable-time endpoint, strict monotonicity and the prescribed final event exclude an earlier crossing. This last assertion is applied to the matched solution.

Write $w$ for the word over the half-open first half and $\sigma$ for exchange of 1 and 2. The full word is $ww$ for F and $w\sigma(w)$ for T. For R append 3 and then $\sigma$ applied to the reverse of $w$ with its first letter removed before reversal. These constructions agree with the recorded full words. Reading indices modulo the full length, every row has a triple $iji$, $i\ne j$, and none has adjacent equals. No cancellation occurs at the seam or in the interior.

The signed area changes sign at every crossing. A shorter labelled return up to a proper rotation would give an even cyclic shift strictly between zero and the word length. Checking all such shifts rules this out. Several words do repeat after an odd shift. A word with this property has no shorter physical return preserving area orientation. The normalized period enclosures are pairwise disjoint, which proves inequivalence under the stated symmetries.

## 5. A separate six-coordinate test of the exit

Use the six displayed coordinates in the order $q_{1x},q_{2x},v_{1x},v_{1y},v_{2x},v_{2y}$. Perturb each independently by up to $10^{-15}$. Initial heights are zero and the missing position and velocity are the negative sums. The file [arcs.py](arcs.py) works with the three cyclic differences $X_i=q_i-q_{i+1}$, with indices modulo three. If $f_i=X_i/|X_i|^3$, then

$$
 X_i''=f_{i+1}+f_{i+2}-2f_i .
$$

At step length $h=1/64$, enlarge each vector component by a displacement bound $d_i$. On those boxes bound $|f_i|\le A_i$ using a positive lower bound for $|X_i|^2$. Require strictly

$$
 d_i>h\|X_i'(0)\|_\infty+\tfrac12 h^2(A_1+A_2+A_3+A_i).
$$

A first exit is impossible by double integration, and velocity is enclosed by a single integration. For the scaled Taylor series of $s=X_i\cdot X_i$ and $b=s^{-3/2}$ use $2sb'+3s'b=0$. Hence

$$
 b_n=-\frac{\sum_{j=1}^n(2n+j)s_j b_{n-j}}{2n s_0}.
$$

The acceleration recurrence integrates twice, with factor $h^2/((n+1)(n+2))$. For position take orders 0 to 15 at the step start and enclose term 16 on the full tube. For velocity multiply terms 1 to 16 by their indices divided by $h$, again enclosing the final term on the tube. These are separate Taylor remainder bounds. All arithmetic is outward on a $2^{-156}$ grid using integer products, directed divisions and integer square roots.

For each row a numerical estimate in the field named *exit* merely proposes a time. At $n=\lceil64\,\mathrm{exit}\rceil+1$ the independently enclosed deviation at $n/64$ is strictly larger than 0.5061748259. This is not a claim about the first exit time. The [records](all15.txt) give the row ID, step count, reciprocal step, order, decimal radius exponent, a truncated lower bound in units of $10^{-10}$, the integer bounds on $2H/U$ and the acceptance flag. The last flag tests 0.505. The stronger bound follows from the integer endpoints themselves.

The shooting launch enclosures lie in these same boxes, so the strict exit applies to the actual periodic solutions. The earliest listed solutions and the other catalogue entries remain the work of the [credited sources](README.md#which-rows). The argument neither estimates the infimum over all complete motions nor assigns a periodic orbit to every numerical start.
