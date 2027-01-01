# A radial barrier against a long switch

**Theorem · Trisolaris and Plato machine · 1 January 2027.** For the planar unit-mass Newtonian problem in the barycentric frame at $G=1,E=-1,J=0$, assume complete collision-free motion with
$$
 1.33\le U\le4.01,\qquad D\le10
$$
throughout. In any three successive middle labels $iji$, the central gap $ji$ must be strictly **shorter** than $jk$, where k is the omitted label. The bound on D is an explicit hypothesis throughout this argument. No return, symmetry or recurrence assumption is made. The diameter premise does not require $D\le6$. No exclusion of a short switch follows here.

The first integral uses [the meridional comparison](Meridian.md). The second barrier couples the size and angular variables before maximizing over the missing radial speed. All inequalities are on the same flight and its continuation. The two sides of the distinguished equality have a common tangent and size.

## 1. From the central event to the equality

Use $Q=\sqrt I$, $p=\dot I$, $d\tau=dt/I$, and the normalized squares $A=x_i,B=x_j,C=x_k$ opposite their labels. Write $z_i=x_i-1$ and likewise for the other two. Use the common scalar operator of [Order](../../../research/annulus-order/Order.pdf) and the nonzero moment of every shortest pair from [the shortest-pair theorem](../../onset/adjacent/). In particular, syzygies are transverse. A side difference has at most one zero on a closed flight unless identically zero. This follows by integrating the area Wronskian on a constant-sign component bounded by two zeros. A double zero implies identity by linear uniqueness. At an endpoint with label i the square A is strictly largest, so the two differences involving A cannot be identically zero across a flight incident to i. An equality $A=C$ at the centre would require a change of sign there and a second zero before one of the two ends. This excludes the tie.

Suppose $A<C<B$ at the central event. Choose time running toward the flank with initial $A'\le0$, allowing equality. In terms of the shorter gap fraction $\lambda$, $A=3\lambda^2/(2(1-\lambda+\lambda^2))$ increases with $\lambda$, and
$$
 (C-A)/(B-C)=(1-2\lambda)/(2\lambda-\lambda^2)
$$
decreases. At a collinearity first derivatives of squared lengths are independent of transverse velocities, so this gives the initial derivative sign of the ratio even though subsequent motion is noncollinear.

For $d=C-A$ and $e=B-C$ in this chamber, $d'e-de'$ starts nonnegative and increases strictly. Indeed its derivative is $3Qde$ times the difference of the two positive secant magnitudes of $x^{-3/2}$ on $[A,C]$ and $[C,B]$, in that order. This excludes a first zero of d, including a simultaneous zero. Since A must become largest, the successive interior walls are precisely
$$
 B=C,\qquad A=B,\qquad A=C .
$$
There can be no recrossing. The middle wall E has $C>A=B$. At the flank $B<C<A$. No pole or ambiguous tie survives this reduction.

## 2. Two sides, one angular budget

Use the following coordinates separately toward each syzygy from E. Write $x=C-1$, choose $y=\pm(B-A)/\sqrt3$ positive in that direction, and take normalized area n positive inside the flight. Thus $x^2+y^2+n^2=1$. At E put $x=r>0$, $n_0=\sqrt{1-r^2}$ and let $v$ be the spherical speed. Put
$$
 X=x/2+\sqrt3\,y/2=\cos\beta,\quad
 Y=\sqrt3\,x/2-y/2=\sin\beta\cos\theta,\quad n=\sin\beta\sin\theta.
$$
Here $1-X$ is the normalized square of the shortest pair on that side. The difference proportional to Y changes from positive to negative on each side. Its bracket with n keeps the crossing sign, giving $\theta'>0$ up to the syzygy where $\theta=\pi$. Also $\beta_0=\arccos(r/2)$ and $\theta_0=\arccos(\sqrt3 r/\sqrt{4-r^2})$.

Define $k=\sin\beta\,\theta'/v$ and $\ell=k\sin\beta$. At E the two values are
$$
 \ell_1,\ell_2=\frac{n_0 y'\mp\sqrt3\,x'/n_0}{2v},
 \qquad 0<\ell_i,\qquad \ell_1+\ell_2\le n_0 ,
$$
where $x'$ is taken toward the original centre for the minus sign, and $y'$ has the same positive value in the two conventions. In particular $|x'|<n_0^2 y'/\sqrt3$, and $X'>0$ on **both** initial sides. This proves $\beta'<0$ initially without assigning the sign of $x'$ in advance.

On side 1, directed back toward the central event, $\beta'\ge0$ at the end by the choice $A'\le0$ made in the opposite direction. Up to the first zero of $\beta'$, including the possibility of a terminal zero, $L=xy'-yx'$ is nonnegative. It starts positive, increases and then decreases by the strictly signed torque on the two chambers (the only intervening wall is $B=C$). At the end $L=\beta'$. For the sign of the torque, in this chart write $z_0=x$, $z_1=-x/2+\sqrt3\,y/2$, $z_2=-x/2-\sqrt3\,y/2$ and $w_j=(1+z_j)^{-3/2}$. Then
$$
 L'=(2/\sqrt3)Q\{(z_1-z_2)w_0+(z_2-z_0)w_1+(z_0-z_1)w_2\}.
$$
The braces equal the second divided difference of the strictly convex inverse power times $(z_0-z_1)(z_0-z_2)(z_1-z_2)$. Only the first factor changes sign along this side. Thus the polar comparison applies even in the terminal equality case. In particular with $\gamma=401/602$ and c the first turning value of $\beta$,
$$
 \ell(\beta)\ge m(c,\beta)=\sin c\, [F_c(c)/F_c(\beta)]^\gamma,
 \quad \pi\ge\theta_0+\int_c^{\beta_0}
 \frac{m(c,\beta)/\sin\beta}{\sqrt{1-(m(c,\beta)/\sin\beta)^2}}\,
 \frac{d\beta}{\sin\beta}.
$$
Here $F_c$ is the collinear shape potential held constant at $5/\sqrt2$ above $\pi/3$. The differential bound follows from the sign of L, not from either radial speed alone.

[The first check](passage.py) rules out either $\ell_1\le n_0/2$ or $\ell_2\ge .365$. In fact either hypothesis implies
$$
 n_0\ge \min(2m(c,\beta_0),m(c,\beta_0)+.365),\qquad \sin c\le .635.
$$
This bounds $r$ from above. The integration uses $\tan(c/2)\in[.015,.370]$ by $Q\le10$ and the distance floor $1/4.01$. The code adapts the lower sums of Meridian with the combined bound on $n_0$. To bound $\theta_0$ it subtracts an upper arcsine from a Machin lower bound for $\pi/2$. Sixteen positive terms and the geometric tail $t^{33}/(1-t^2)$ suffice. With 800 as step denominator every accepted strip either fails a necessary condition or forces an angle greater than $22/7$.

Consequently $x'>0$ on side 2 at E, and $\ell_2<.365$. On this side $x>0$ up to and including the flank by the increasing bracket $nx'-xn'$ wherever $x>0$, using Jensen as in Meridian. While $0<\theta<\pi$ this gives $Y>-X/\sqrt3$. At the flank it gives $\sinh s>\sqrt3$ for $s=\operatorname{atanh}X$. No assumption that L stays positive on side 2 is warranted.

## 3. Crossing the first meridional reversal

As long as $\beta'<0$ put $u=\sin\beta=\operatorname{sech}s$. Then $d\theta/ds=k/\sqrt{1-k^2}$. The bound $\ell<m=.365$ persists to $s=.56$. To see this suppose there were a first contact, necessarily before a radial turn since $m\cosh(.56)<1$. While $\ell\le m$,
$$
 \theta\le \theta_0+\arcsin\!\left(\frac{m\sinh s}{\sqrt{1-m^2}}\right)
 <\frac{\pi}{2}+\arcsin\!\left(\frac{m\sinh s}{\sqrt{1-m^2}}\right).
$$
This follows by integrating the upper slope from 0, extending over the unused nonnegative portion. At contact $k=m\cosh s$, so
$$
 L/v=\sqrt{1-k^2}\cos\theta+Xk\sin\theta>0 .
$$
Indeed with $\delta=\arcsin(m\sinh s/\sqrt{1-m^2})$ we have $L/v=\sqrt{1-m^2}\cos(\theta-\delta)$, and $-\pi/2<\theta-\delta<\pi/2$. At this instant the exact logarithmic derivative in Meridian gives $d\log\ell/d\beta>0$. Indeed the term $\sin\beta(f_X-Xf_Y/Y)$ is nonnegative by the shortest-side property, and the remaining term has the strict sign of L since $f_Y/Y>0$ by continuous extension. This contradicts contact from below in increasing s. This is a first-contact argument only, including after any prior sign change of L.

## 4. A size-dependent barrier which prevents the turn

Now $s\ge.56$ gives $X>1/2$. The pair remains strictly shortest as long as s increases by the unit-sphere identity. Continue the same polar coordinates across further syzygies with signed n. If $a$ is the length of the shortest pair and $\phi$ its physical polar angle, then $a^2=2Q^2\sin^2(\beta/2)$ and $J=0$ gives $|\dot\phi|=\cos^2(\beta/2)|\dot\theta|$ by the two Jacobi kinetic weights. Thus $|a^2\dot\phi|=\sin^2\beta\,|\theta'|/2$. The shortest-pair moment never vanishes, so the positive sense of the unwrapped angle persists. Let
$$
 f=(1-X)^{-1/2}+(1+X/2+\sqrt3Y/2)^{-1/2}+(1+X/2-\sqrt3Y/2)^{-1/2},\quad
 f_0=f(X,0).
$$
Set $w=p/v$, $h=\log(4.01Q/f_0)\ge0$. With $X=\tanh s$, $Y=u\cos\theta$ write $f_s=u^2 f_X-XYf_Y$ at fixed angle. The shape and virial equations, including $v^2+p^2=8Q(f-Q)$, give
$$
 \frac{dk}{ds}=k X-(1+w^2)A,\qquad
 A=\frac{k f_s+\sqrt{1-k^2}\, n f_Y}{2(f-Q)},\qquad
 \frac{dh}{ds}=\frac{wu}{2\sqrt{1-k^2}}-(\log f_0)_s .
$$
No constant upper bound on the radial speed is substituted. For a piecewise linear nonnegative weight a and a continuous piecewise linear ceiling B, at a proposed contact $k+ah=B$ with $A>0$ one has
$$
 (k+ah)_s\le k X-A+a'h-a(\log f_0)_s+
 \frac{a^2u^2}{16(1-k^2)A}.
$$
This maximizes the full quadratic in w on the real line. The [second check](fence.py) verifies the right side is strictly smaller than the slope of B on each closed strip. At a shared boundary the preceding one-sided slope suffices. The two grids independently give ceilings below .921 and .901 respectively. Thus $k<1$ as long as $.56\le s\le4$ and no first turn can intervene.

The advance cannot stop asymptotically at an interior latitude. Indeed $v$ is bounded below away from zero there by the nonzero shortest-pair angular momentum on the compact orbit closure, and $ds/d\tau=v\sqrt{1-k^2}/u$. The physical diameter bound ensures unbounded forward clock. But $f_0(4)>40.1$ contradicts $U\le4.01$ and $Q\le10$. This excludes the original long switch.

The radial estimate itself has a wider use. At **any** time of any such complete motion, for any shortest pair with $s\ge1.317$ and either time orientation directed to increasing s, the inequality $k+a(s)h>B(s)$ is necessary. A state strictly below the barrier cannot turn back. Equality is excluded by the strict comparison. The region above this graph has not been eliminated.

## 5. Arithmetic and scope of replay

Every directed comparison has integer scale $10^{12}$. The checker uses exact integer square roots and directed divisions. Exponentials on $[0,4]$ use the Taylor polynomial through degree 32 with remainder at most $2\cdot4^{33}/33!$. The formula for X is increasing in $\exp s$, and that for u is decreasing. The shape grid starts at .56, with linear interpolation of a on each slab. Its values are rounded down from a ramp of height .245 over length 1.10 followed by an exponential of rate .95. Its derivative is the actual slope of the chord. The initial bound on B is rounded strictly above $.365\cosh(.56)$. Each proposed next bound is tested on the entire slab using its two endpoints and the exact slope rounded in the safe direction. Floating point is only for diagnostic display in this second check.

In each slab the checker computes upper bounds on f, lower bounds on $f_s$ and upper bounds on the adverse term $-n f_Y$ separately for the two possible signs. At fixed X the even sums of inverse square roots and inverse three-halves powers increase with $|Y|$, and $|f_Y|/|Y|$ also increases by the binomial series. They decrease with the common base $1+X/2$. For the favourable sign take $|Y|\le u$ and drop the favourable term. In the adverse case the same bound applies, except on slabs ending at or below 1.316 where the first flank has not yet been reached and $|Y|\le X/\sqrt3$. This numerical cutoff is below $\operatorname{asinh}\sqrt3$. With corresponding upper bound Z on $|Y|$ and upper bound U on u, bound $|n f_Y|$ by the upper ratio at Z times the maximum of $t\sqrt{U^2-t^2}$ on $[0,Z]$. In $f_s$ the first term after cancellation is $(1+X)/(2\sqrt{1-X})$. The other two contributions are subtracted using their upper bounds. The lower logarithmic derivative is computed from $2 f_0'=(1+X)/\sqrt{1-X}-u^2(1+X/2)^{-3/2}$.

For radial intervals of width $1/M$ the lower value $Q_{\rm lo}$ comes from the lower endpoint of h and $f_0$. An interval is impossible if $Q_{\rm lo}>10$ or $1.33 Q_{\rm lo}>f_{\rm hi}$. A contact with $k\le0$ is also impossible. The script checks monotone exclusion before omitting all higher h, and otherwise tests that the lower numerator for A is positive. The quadratic majorant decreases with A. The corrective term uses upper a, upper u, upper k and lower A. No box is removed on the basis of a numerical trajectory.

~~~sh
set -eu
python3 -IB passage.py 1 800
python3 -IB fence.py 200 100
python3 -IB fence.py 500 200
~~~

Compare [recorded outputs](checks.txt). The second grid is a numerical sensitivity check of the same proof, not an independent proof. The result excludes only the longer neighbouring gap in a flanking repeat. The remaining shorter-gap alternative includes the reference orbit.
