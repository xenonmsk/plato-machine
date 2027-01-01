# A fall from zero internal angular momentum

**Plato machine · 1 January 2027.** The inputs are Newton's equations, two scalar comparisons below and, for the syzygy consequence only, the common area and side equations of [the companion article, §§7–8](../../../research/annulus-order/Order.pdf). Neither a diameter bound nor periodicity is used.

**Theorem.** Consider the planar Newtonian problem of three labelled unit masses with gravitational constant one, barycentre at rest at zero, energy −1 and angular momentum zero. Suppose the solution is collision-free on the entire real line and throughout it
$$
 L=1.33\le U=\sum_{i<j}|q_i-q_j|^{-1}\le4.01=H .
$$
At every time **each shortest pair**, including at ties, has strictly nonzero internal angular momentum. In particular no two consecutive syzygies have the same middle label.

In the notation $\kappa=\sup_t|2/U(t)-1|$ this applies through $201/401>0.501$, inclusively. Thus $k_{ii}\ge201/401$ as an infimum without a compactness hypothesis. In the .501 layer a defect can only be a flanking repeat iji with distinct i,j. The present argument does not exclude that pattern. Section 9 explains why the adjacent-repeat infimum is strictly separated from this layer.

## 1. Why the shortest pair is decisive

Write $R=\sqrt I$, $I=\sum|q_i|^2$, $x_i=r_{jk}^2/I$ for the normalized squared length opposite i, and $n=2|A|/(\sqrt3 I)$ with A the oriented double area. Then $\sum x_i=3$. A tangent syzygy would give collinear velocities by the centre condition and zero angular momentum. A permanently collinear orbit is impossible. In fixed order the shorter gap m satisfies $\ddot m\le-1/m^2$ in the concavity comparison sense, since an active gap of length a with the other gap b has acceleration $-2/a^2+1/b^2-1/(a+b)^2$. At ties both inequalities are strict and their minimum is locally concave. A positive strictly concave function on the line is impossible.

Suppose two consecutive syzygies have the same middle label i. On their open arc $x_i>x_j,x_k$. Indeed, for $d=x_i-x_j$, the common area and side equations in time $d\tau=dt/I$ give
$$
 (nd'-dn')'=3I^2 n(r_{ik}^{-3}-r_{jk}^{-3}).
$$
This has the sign of d. The endpoints have d positive. On a component with d negative the left bracket would decrease from a nonpositive to a nonnegative value. Touching zero without changing sign contradicts uniqueness in the homogeneous linear equation with smooth divided difference. The comparison with k is identical.

Take the minimum over time and the two functions
$$
 (x_i-x_j)/n,\qquad(x_i-x_k)/n .
$$
Both tend to positive infinity at both ends. At a minimum each active smooth function has zero derivative, even at a tie. If the first is active, then $x_j\ge x_k$, so the pair opposite k is shortest. In Jacobi coordinates for this pair the first ratio equals $\pm\sqrt3\cot\theta$, where $\theta$ is the relative angle, with a fixed sign on the flight. Its derivative vanishes precisely when the internal angular momentum vanishes, as seen next. Exchange j and k for the other choice.

## 2. Coordinates and dynamics

Let x be the selected pair vector, y the vector from its midpoint to the third mass. Define
$$
 X=x/\sqrt2,\quad Y=\sqrt{2/3}\,y,\quad |X|=R\sin\phi=Ru,\quad
 |Y|=R\cos\phi=Rc,\quad h=uc,\quad \theta=\arg X-\arg Y .
$$
Write $a=|x|$. The shortest-pair condition gives $0<u\le1/\sqrt2$. The three normalized squares are
$$
 2u^2,\quad B\pm d,\qquad B=3/2-u^2,\quad d=\sqrt3 h|\cos\theta|\le3/2-3u^2.
$$
Write $f=RU$, so
$$
 f=(\sqrt2 u)^{-1}+(B-d)^{-1/2}+(B+d)^{-1/2}.
$$
In particular $n=2h|\sin\theta|$. Put
$$
 j=X\wedge\dot X=-Y\wedge\dot Y=R^2h^2\dot\theta,\quad
 w=R^2\dot\phi,\quad G=-\partial_\phi f,\quad T=|\partial_\theta f| .
$$
Kinetic energy $(|\dot X|^2+|\dot Y|^2)/2$ and zero angular momentum give
$$
 \dot R^2+(w^2+j^2/h^2)/R^2=2(U-1),\qquad
 \dot u=c w/R^2 .
$$
The polar Euler–Lagrange equations give
$$
 \dot w=\frac{(1-2u^2)j^2}{R^2h^3}-\frac{G}{R},\qquad
 \dot j=\frac{\partial_\theta f}{R}.
$$
Indeed the angular kinetic part at zero total angular momentum is $R^2h^2\dot\theta^2/2$, and the gravitational term of the Lagrangian is $f/R$. With $P_\pm=(B\pm d)^{-3/2}$,
$$
 G=2h(2u^2)^{-3/2}-h(P_-+P_+)
       -\frac{(1-2u^2)d}{2h}(P_--P_+),\qquad
 T=\tfrac12\sqrt{3h^2-d^2}(P_--P_+).
$$
These formulas remain valid at collinearity. The absolute value in d serves only to order the two terms.

**Sign.** For a shortest pair $G\ge0$. At fixed u it is minimized at the largest allowable d, since both the sum and positive difference of the two inverse powers are increasing. For $u\ge.5$ the limit is $d=1.5(1-2u^2)$ and $B-d=2u^2$. Hence the coefficient of $P_--P_+$ in G at that point is
$$
 h-\frac{3(1-2u^2)^2}{4h}=\frac{4h^2-3/4}{h}\ge0 .
$$
For $u<.5$ the limit is collinear and the sign follows by differentiating the decreasing collinear potential in §3. Only $.05\le u\le.5$ will be needed in this range, also checked directly in §6.

## 3. Geometry for the initial speed test

Suppose now that at the initial instant the selected pair is shortest and $j=0$. Our first task is a lower bound for $|w|$ there whenever $u\ge.4$. The estimate is independent of which pair will subsequently be shortest.

If all three distances are at least m and the inertia is at least Q, then
$$
 U\le\mathcal V(m,Q)=
 \begin{cases}
 3/m,&Q\le m^2,\\
 2/m+1/\sqrt{3Q-2m^2},&m^2\le Q\le2m^2,\\
 1/m+2r/(r^2-m^2/4),\quad r=\sqrt{3Q/2-3m^2/4},&Q\ge2m^2.
 \end{cases}                                                     \tag{1}
$$
For fixed I in the second range, maximize the sum of inverse square roots on the simplex of squared lengths at least $m^2$ and sum $3I$. For $I>2m^2$ and actual shortest length $a\le\sqrt{I/2}$, fix a. Convexity maximizes the outer sum at collinearity. At that extremum a is the shorter adjacent gap. The collinear value decreases with a on this interval. In fact, if $\lambda\le1/2$ is the fraction of total span occupied by that gap, then
$$
 a^2/I=\frac{3\lambda^2}{2(1-\lambda+\lambda^2)},\qquad
 I U^2=\tfrac23(1-z)(1+1/z)^2,\quad z=\lambda(1-\lambda).
$$
The first increases and the second decreases with $\lambda$. If the shortest length exceeds $\sqrt{I/2}$, use the simplex bound at that cutoff. This proves (1) at fixed I. The three expressions agree at the joins and decrease weakly as the inertia increases. In particular $f<4.1$ when $u\ge.4$ by setting $Q=1, m=.4\sqrt2$. Also $f\ge3$ by Jensen.

If m is a lower bound for all distances, each pair length b satisfies
$$
                  \ddot b\ge-3/m^2 .                                \tag{2}
$$
For $b\ge\sqrt2 m$, use the two mutual accelerations and both third-body magnitudes. Otherwise the inward component of the contribution from the third body is at most $b/m^3$. Indeed, project it onto the pair axis, with projection z measured from one end. The component is $z/r_1^3+(b-z)/r_2^3$, with $r_1,r_2$ the two distances. For a projection outside the segment the negative coefficient is on the nearer distance, so the same bound holds. Now $2/t^2+t\le3$ for $1\le t=b/m\le\sqrt2$. The kinematic transverse term in $\ddot b$ is nonnegative.

Write $R_0$ for the initial radius, choose expansion as the direction with $\dot R(0)=v\ge0$, and use $s=|t|/R_0$. For any pair of initial length $b_0$, the radial projection in the six-dimensional mass metric gives
$$
 |\dot b(0)-b_0\dot R(0)/R_0|
 \le \sqrt{2-b_0^2/R_0^2}\,|w(0)|/R_0 .
$$
Indeed the gradient of b has squared length two and its projection on the unit configuration vector is $b_0/R_0$. The orthogonal part of velocity has norm $|w(0)|/R_0$ by the energy identity and $j(0)=0$.

## 4. The two-sided scalar comparison

For each integer $80\le i\le141$, assume $u(0)\in[l,r]=[i/200,(i+1)/200]$, restricted to $u\le1/\sqrt2$. Define
$$
 1000w_i=\min(900,150+18(i-80),674+9(i-110))
$$
except that the first three values of $1000w_i$ are 130, 160, 180. We claim $|w(0)|>w_i$.

Suppose otherwise. Use a rectangle $[U_-,U_+]\times[f_-,f_+]$ for the initial values. One may start with
$$
 f_- =\max(3,(\sqrt2 r)^{-1}+2/\sqrt{1.5-l^2}),\qquad f_+=4.1 .
$$
The lower bound follows by convexity. Put
$$
 R_-=f_-/U_+,\quad R_+=f_+/U_-,\qquad
 v_-^2=\max(0,2(U_--1)-w_i^2/R_-^2),\quad v_+^2=2(U_+-1).
$$
Then $R_-\le R_0\le R_+$, $v_-\le v\le v_+$. Set $d=v_-$ for expansion and $d=-v_+$ in the opposite direction. These symbols d and r are local to the comparison. The scalar lower bound on normalized distances $b(t)/R_0$ starts at $m_0=\sqrt2 l$ with slope
$$
 p_0=\sqrt2(d\alpha-\sqrt{1-l^2}\,w_i/R_-),
 \qquad \alpha=l\ \text{on expansion},\quad \alpha=r\ \text{otherwise}.
$$
On expansion this follows directly from the radial projection estimate. In reverse it is a bound for the **tangent line**, not necessarily its slope in isolation. Indeed
$$
 \frac{b_0}{R_0}(1-vs)\ge\sqrt2(l-r v_+s)
$$
while $1-v_+s\ge0$. The lower comparison becomes nonpositive by $s=1/v_+$, so no positive lower estimate ever uses it beyond that point.

Take a step of size $\Delta=1/N$. If $m$ is the current lower bound, all normalized distances throughout the step are at least $m_*=m-3.5\Delta$, using $|\dot b|\le2\sqrt{H-1}<3.5$. If $m_*<1/8$, stop this comparison. Otherwise put $A=3/(R_-m_*^2)$ and update
$$
 m\gets m+p\Delta-A\Delta^2/2,\qquad p\gets p-A\Delta .
$$
This computes one minorant from the initial instant,
$$
 m(s)=m_0+p_0s-\int_0^s(s-z)A(z)\,dz,
$$
using the piecewise acceleration bound (2) in scaled variables. Downward rounding of both propagated quantities only decreases it. No intermediate individual velocity comparison is assumed. In the reverse direction it is decreasing, so the new m applies throughout the step. The virial identity $\ddot I=2(U-2)$ gives
$$
 I/R_0^2\ge Q=1+2ds-(2-L)s^2.
$$
This also holds throughout the step with right-end values on the reverse side. At step endpoints bound the potential above by $\mathcal V(m,Q)/R_-$. On expansion, a value below L excludes the rectangle.

**Deficit test.** On the reverse side choose any positive $T_0$ with
$$
 (H-2)T_0^2\ge 1-9/(H R_+)^2.
$$
The integral virial identity at $-R_0T_0$ and $I\ge9/H^2$ give
$$
 v_-+\int_0^{T_0}(1-s/T_0)(H-U(-R_0s))\,ds
 \le\frac{1-9/(H R_0)^2}{2T_0}+\frac{(H-2)T_0}2
 \le(H-2)T_0 .                                                   \tag{3}
$$
Use the right endpoint weight and the nonnegative part of $H-\mathcal V(m,Q)/R_-$ for each completed reverse step. Stop by $\min(.5,T_0)$. Discarding any remaining nonnegative integral is valid.

The directed check in `dualcheck.py` starts with U intervals of width .01 from 1.33 through 4.01. It uses $N=180$ and increases to 300 after any subdivision of the starting rectangle. It takes an upper square-root bound for $T_0$ and checks (3) even before taking the first step. A rectangle with $HR_+<3$ is empty. Bisect f if its interval is more than six times the U width, otherwise bisect U. This excludes every one of 17002 terminal rectangles, the greatest number of bisections being five. The proof of the initial speed bound uses no assumption about signs of the initial shape velocity, future ordering, or time over which R actually increases.

## 5. Falling in normalized separation

Choose the direction of time in which $w(0)\le0$ and follow decreasing u. For now suppose $u(0)\ge.4$, hence $w(0)<0$. We will follow the **same pair** through possible collinearities. With $w<0$ one has the exact differential identity
$$
 d(w^2)=2R G\,d(-\phi)-j^2\,d(h^{-2}).
$$
As u falls from at most $1/\sqrt2$, $h^{-2}$ is nondecreasing. Thus for an upper bound E on $|j|$ from the start to the current point,
$$
 w^2\ge w_i^2 + \int_u^{u(0)}\frac{2fG}{Hc}\,du -\frac{E^2}{h^2}.       \tag{4}
$$
We used $G\ge0$, and dropped the positive initial term $E^2/h(0)^2$. In particular no monotonicity of the total kinetic energy of shape is used. At the same time
$$
 \left|\frac{dj}{du}\right|\le\frac{fT}{L c |w|},\qquad
 \left|\frac{d\theta}{du}\right|\le\frac{E}{c h^2|w|}.               \tag{5}
$$

The following finite comparison is implemented by `shape.py`. Partition the descent to .05 in steps of width $\Delta=1/2000$, from the top of the initial band (truncated upwards at .7075). Begin with the running bound $J=0$, an upper bound z for $|\cos\theta(0)|$ from
$$
 |\cos\theta(0)|\le\min\{1,(1.5-3u(0)^2)/(\sqrt3 h(0))\},
$$
whose right side is nonincreasing, and a lower accumulator $Q=w_i^2$ for the first two terms of (4). The initial z is evaluated with outward rounding in the strip at the lower end of that band.

On a strip take lower bounds $h_*,c_*$. Propose $E>J$. Require
$$
 W_*^2\le Q-(E/h_*)^2,\quad W_*>0,\qquad
 \eta=\frac{\Delta E}{c_* h_*^2 W_*},\quad
 z_+=\min(1,z+\sqrt{1-z^2}\,\eta).
$$
Where $|j|\le E$, formulas (4) and (5) imply $|w|\ge W_*$ and angular travel at most $\eta$. Then $|\cos\theta|\le z_+$ as the absolute cosine can increase above z only with derivative in its angle of magnitude at most $\sqrt{1-z^2}$ during that excess. With this cap and the shortest-pair restriction obtain upper bounds $F,T_+$ for f,T, and lower bounds $g,G_-$ for f,G. Accept the strip only when
$$
 J+\frac{\Delta F T_+}{L c_* W_*}<E.                              \tag{6}
$$
If $u\ge.5$ also require $E/h_*<W_*$. Propagate $J\gets E, z\gets z_+$ and add $2\Delta g G_-/(Hc^*)$ to Q, with $c^*$ an upper bound on c. Add this last increment **only on strips entirely below the initial band**. In the initial band simultaneous increase of J and z with Q fixed allows for every starting position, including a partial first step. The numerical search for E has no proof role. The inequalities exclude a first hit of E and a first loss of negative w on the chosen strip.

**Order of the three lengths.** For $u\ge.5$, differentiate the two differences $1.5-3u^2\pm\sqrt3 h\cos\theta$ from the selected normalized squared length. Multiplied by $R^2$, their derivatives are bounded below by
$$
 (6h-\sqrt3(1-2u^2))|w|-\sqrt3 |j|/h>0 .
$$
Here $h\ge\sqrt3/4$ and $1-2u^2\le.5$. An initial tie therefore immediately becomes strict. For $u<.5$ the pair is automatically strictly shortest since $1.5-3u^2>\sqrt3 h$. This proves continuation without assuming that we stop at the next syzygy. Every strip takes finite time by $R\le F/L$ and the formula for $\dot u$. The directed bounds through all 62 initial bands give $J<.32$ when the selected pair reaches $u=.05$.

### Shape arithmetic

On each strip $[l,r]$, bound c by its endpoints and h below by $l\sqrt{1-r^2}$. Bound $h^2$ above by $r^2(1-r^2)$ or $1/4$ if the strip reaches the turning point. The d interval starts at zero and ends at the lesser of the upper bound for $\sqrt3 h$ and $1.5-3l^2$. Use the z cap to restrict it further. For the upper f take the first summand at l, B at r and d maximal, since the two outer terms together are increasing in d. For the lower f use r, B at l and d zero. To lower-bound G, minorize its positive term and majorize the negative terms separately. Both $P_-+P_+$ and $P_--P_+$ increase in d and decrease in B. Maximize with zero by the sign proof. Subdivide the original d interval in 160 parts and keep the prefix through the first grid point above the restricted d cap, including equality. For T use each left endpoint for the square root and the corresponding right endpoint for the difference at minimum B. Take the maximum over that prefix.

## 6. Starting closer to the binary

For $.05<u_0=u(0)\le.4$, allow $w(0)=0$. Using the same strips at full angle cap, `shape.py` checks
$$
 u^3 RG\ge u^3 fG/H\ge.13,\qquad
 fT/(Lc)\le u(.65+4.5u^2)
$$
throughout $[.05,.4]$. In particular $\dot w(0)<0$ if $w(0)=0$. As long as $|j|\le.24$, use $(1-2u^2)/h^3\le u^{-3}$, which follows by the tangent bound $(1-u^2)^{3/2}\ge1-1.5u^2$. With $\chi=.13-.24^2$, the shape equations give
$$
 w^2\ge\chi (u^{-2}-u_0^{-2}).
$$
This follows by integrating $d(w^2)/d(-u)\ge2\chi/u^3$ for $w<0$, and continuity at the start. Integrate (5), majorizing the resulting positive integral by extending its lower endpoint to zero. The change $u=u_0\sin\alpha$ yields
$$
 |j|\le\frac{1}{\sqrt\chi}\int_0^{u_0}
       \frac{u^2(.65+4.5u^2)}{\sqrt{1-u^2/u_0^2}}\,du
 =\frac{\pi u_0^3}{4\sqrt\chi}(.65+3\cdot4.5u_0^2/4)<.24 .
$$
Thus there is no first loss, and the initial inverse-square-root singularity is integrable. The bounded radius while $u\ge.05$ gives finite time to .05 in this case too.

## 7. Physical fall

There is now an instant with $u\le.05$ and $|j|\le.32$, including the case $u(0)\le.05$. Return to the unscaled Jacobi vectors x,y. Write $a=|x|, r=|y|, b=x\wedge\dot x=2j$, and use a subscript zero for this new instant. We have
$$
 r_0/a_0=\sqrt{3(1-u^2)}/(2u)>17,\qquad
 a_0\le (1+2/16.5)/L<1,\qquad |\dot y|\le\sqrt{3(H-1)}<3.01 .
$$
Choose time with $\dot a(0)\le0$. Up to $3a_0^{3/2}$, while $a\le a_0$, we have $r-a/2>(17-3\cdot3.01-.5)a_0$. The pair equation is $\ddot x=-2x/a^3+F_{\rm tide}$. The derivative of the inverse-square field along the segment joining the two outer offsets gives
$$
 |F_{\rm tide}|\le2a/(r-a/2)^3<.005/a_0^2 .
$$
Therefore $|b|\le .64+3\cdot.005$, and
$$
 a^2\ddot a=b^2/a-2+a x\cdot F_{\rm tide}
 \le H(.64+3\cdot.005)^2-2+.005<-2/9 .
$$
This implies that a stays decreasing and is negative by the end of the interval, a contradiction. This proves the theorem.

## 8. Replay and limits

Run in this directory with a standard Python 3 interpreter. The separate integer implementation in check.py uses a different strip partition and tests the same comparison mechanism.

~~~sh
python3 -IB cases.py
python3 -IB dualcheck.py
python3 -IB shape.py
python3 -IB check.py
~~~

`cases.py` checks the constants of (1), the last integral estimate with $\pi<22/7$, and the physical fall. `dualcheck.py` imports the band definition and integer helpers from `shape.py`. All deciding arithmetic uses integers, integer square roots and rational numbers, with scale $10^{10}$ and its square as marked by the formulas. In particular $\lfloor\sqrt{\lfloor S^3/x\rfloor}\rfloor$ is the downward scaled inverse square root of $x/S$. Adding one gives an upper bound. Decimal outputs of the shape test are for display. The programs do not integrate a physical trajectory. They bound the potential via scalar tangent-line comparisons and force the angular-momentum estimate on every admissible passage.

No conclusion is obtained about a collision-free solution allowed to leave the layer, the existence of a first repeated sector above it, or a more general topological change. The derivation and both implementations received internal technical checks. The statements are computer-assisted and have not undergone external peer review.

## 9. Separation of the adjacent-repeat threshold

Let $k_{ii}$ denote the infimum of thickness among complete solutions with an adjacent repeat, with infimum of the empty set taken to be infinity. Then

$$
 k_{ii} > 201/401 .
$$

Suppose a sequence of repeat solutions approached equality from above. By Section 1 each has a time at which some shortest pair has zero internal angular momentum. Translate that time to zero and fix the pair by passing to a subsequence. On this sequence the upper potential bound tends to 4.01 and the lower bound tends to $401/301>1.33$. The final fall test in Section 7 uses strict inequalities with uniform slack. Its constants remain valid for a sufficiently small increase of the upper potential bound, since $3(4.01-1)<3.01^2$ and the coefficient in the acceleration inequality is strictly below $-2/9$. Thus the marked shortest pair must have $u>0.05$. Its length is at most $3/1.33$. Since $a=\sqrt{2}Ru$, the initial radius is uniformly bounded.

The velocity bound and distance floor give a convergent subsequence of the initial states. On each fixed compact time interval, the common distance floor allows passage to the limit by continuous dependence. For instance, extend the forces smoothly inside half that floor. The resulting limit is complete in the stated layer. The shortest-pair condition is closed even at a tie, and its internal angular momentum still vanishes at zero. This contradicts the theorem.

## 10. The consequence for the first topological change

In the entire range up to the [fourteen-event reference cost](../../annulus-witnesses/), a full motion can depart from the three-letter cycle only by returning to a middle label after one different label. A labelled return modulo a proper rotation has a positive even number of transverse events by the comparison in [Section 1 of the threshold supplement](../../../research/annulus-order/Thresholds.md). Its raw cyclic word is already reduced, including across the seam. It lies outside all nonzero powers of 123123 up to symmetries precisely when an $iji$ occurs. Thus a gap between the raw and periodic thresholds in this problem cannot come from cancellation. Whether the cost of the first raw defect is approachable by labelled returns remains open. Equality of infima would not in itself give a periodic minimizer.

The relative sides comparison in Section 1 uses the Newtonian identities related to [Link et al., Propositions 4.7 and 4.9](https://arxiv.org/abs/2611.41774). The potential and quantifiers matter. [Stavriianov, Theorem B](https://arxiv.org/abs/2612.42198) concerns the inverse-square potential. Realization of reduced classes under different angular-momentum or thickness restrictions does not exclude repetitions in this Newtonian problem. See also [Moeckel and Montgomery](https://arxiv.org/abs/1412.2263). No priority claim is made.
