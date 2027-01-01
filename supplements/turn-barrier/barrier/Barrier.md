# A pair of barriers for a complete turn

For complete collision-free planar motion of three unit masses, set $G=1,E=-1,J=0$ in the barycentric frame. Syzygies record physical middle labels. Use [the normalized side and area equations](../../../research/annulus-order/Order.pdf), in particular (6). The monotonicity needed here is proved below.

**Claim.** If $U\le 4.002$ and $\sqrt I\le 2.237$ throughout the motion, no three consecutive transverse syzygies have labels $iji$ with $i\ne j$. The [entrance estimate](Entry.md) is part of the proof.

The comparison works on a single chosen flight of the turn. It does not shoot a family of orbits or integrate flow jets. A scalar lower barrier from each end is transported to the same shape section. The two lower bounds are incompatible there.

## 1. Removing the radial variables

Let $R=\sqrt I$, $f=RU$, $D=\dot I/2=R\dot R$, $M=2R+R\dot R^2$. Dots denote physical time derivatives. Use $B=2.237$ and $H=4.002$. If $R\le B$ everywhere, integration towards larger R gives
$$
 D^2\le 2(B-R)(R+B-3),\qquad 3-B\le R\le B .
$$
Indeed $d(D^2)=(U-2)dI$ and $U\ge3/R$. Follow a strictly rising branch, reversing time as necessary. At the end $r$ its derivative is zero, or tends to zero along a sequence on an infinite bounded monotone branch. Then $D^2\le 2(r-R)(r+R-3)$. For a nonstationary point this requires $r+R>3$, and replacing $r$ by $B$ increases the bound. At a stationary point below $3-B$ one has $\ddot I>0$ and obtains a contradiction from nearby rising points. It follows that
$$
 A=2f-M,\qquad
 A_-:=2(f-B)\le A\le A_+:=2(f-f/H),\qquad f\le BH .
$$
Indeed $M\le2B$ since $R+B-3\le R$, and $M\ge 2R\ge2f/H$. In particular $A_->0$. These three shape-dependent estimates are all the radial information needed below.

## 2. A scalar over the shape cylinder

Let $x_k=|q_i-q_j|^2/I$ denote the side opposite the missing label k. On either flight of a turn put
$$
 y=1-x_k,\quad \rho=\sqrt{1-y^2},\quad
 \xi=(x_i-x_j)/\sqrt3=\rho\cos\theta,\quad n=\rho\sin\theta .
$$
Choose signs for $\xi$ and the normalized double area n so the initial event has $\xi>0$, the final event has $\xi<0$ and $n>0$ between them. The azimuth increases strictly from 0 to $\pi$ by the signed Wronskian comparison. In detail the two normalized opposite sides exchange strict order at the endpoint syzygies. For their difference d, $(nd'-dn')'$ has the sign of d by Order (6). A sign interval between two zeros is impossible and a double zero violates uniqueness. At the unique crossing $nd'-dn'<0$ and its value is maximal there. This includes strict angular speed at the ends by transversality. The two Jacobi vectors cannot vanish, since there is no collision and k is never the middle body here.

Start at the **central** event and choose the direction along which y initially does not increase. This is the forward comparison. The backward comparison starts at the other end of the **same flight**, reverses time, and reverses the sign of $\xi$ so its own angle also starts at zero. It has no slope restriction. At either starting end $y>-1/2$ because $ij$ is a consecutive gap on a straight line. We use both comparisons up to $\theta=\pi/2$.

Now use $d\tau=dt_{\rm phys}/I$, denoting $\tau$ derivatives by primes. Put $x=\cos\theta$, $d=\sqrt3\,\rho x/2$, and write
$$
 w_0=(1-y)^{-3/2},\qquad w_\pm=(1+y/2\pm d)^{-3/2},\qquad
 f=(1-y)^{-1/2}+(1+y/2-d)^{-1/2}+(1+y/2+d)^{-1/2}.
$$
With a common coefficient Q the needed equations from Order take the form
$$
 n''+Qn=0,\quad y''+Qy=R(2w_0-w_--w_+),\quad
 \xi''+Q\xi=\sqrt3 R(w_--w_+).
$$
The squared speed on the unit sphere is $E_s=8R(f-R)-4D^2=4RA$.

Introduce the new coordinates
$$
 z=y/\rho,\quad t=\frac{y}{1+\rho},\quad
 y=\frac{2t}{1+t^2},\quad \rho=\frac{1-t^2}{1+t^2},\quad
 \ell=\xi n'-n\xi'=\rho^2\theta'>0,\quad
 g=\frac{yn'-ny'}{\ell}=zx-\sin\theta\,z_\theta .
$$
Here t is a compactified coordinate, not physical time. At each end $g=z$. At the shared halfway section $t$ is the same for the two comparisons and **their g values sum to zero**.

Differentiation removes Q. In $d\gamma=-dx/(1-x^2)$ write
$$
 \frac{dt}{d\gamma}=C(t,x,g)=\tfrac12(1-t^2)(yx-\rho g),
$$
$$
 \frac{dg}{d\gamma}=K(t,x,g;A)=
 \frac{\rho}{4A}\{1-x^2+(\rho g-yx)^2\}
 [w_-+w_+-2w_0+\sqrt3\,g(w_--w_+)].
$$
Indeed $\ell'=-\sqrt3 Rn(w_--w_+)$, while $(yn'-ny')'=Rn(w_-+w_+-2w_0)$. Also $E_s=\ell^2(1+\rho^2 z_\theta^2)/\rho^2$. The azimuth is a regular independent variable in the open quadrant. For a lower bound on K use $A_-$ when the last bracket is negative and $A_+$ when it is positive.

## 3. Two starts

When $t\ge0$, convexity gives $f\ge (1-y)^{-1/2}+2(1+y/2)^{-1/2}$, increasing in y. The program checks $t<t_{\max}$ with $t_{\max}$ the dyadic rounding of .825. For $x_0\le x\le1$ it also checks $t>t_c$ with $t_c$ the dyadic rounding of −.17. Indeed, at the syzygy $y>-1/2$, and $1+y/2-\sqrt3\rho/2$ is increasing on $[-1/2,0]$. At $t_c$ even the minorant
$$
 (1+y/2-\sqrt3\rho x_0/2)^{-1/2}+1/\sqrt2+1/\sqrt{3/2}
$$
exceeds $BH$. Thus t starts to the right of that cut and cannot cross it on this initial strip. All squared sides are at most two and $BH<1/\sqrt{.013}+2/\sqrt2$, so all normalized squared sides exceed .013. The clipping in the arithmetic only uses this restriction.

For a lower graph $g\ge G(t,x)$ it suffices to have
$$
 -(1-x^2)G_x+C(t,x,G)G_t<K(t,x,G;A).
$$
At any putative first contact the derivative points inwards. It suffices to check this on both pieces of a corner, since either one-sided derivative along an approaching path then has the same strict sign.

For the forward comparison take $G=z(t)-(1-x)$ on the first strip. Dividing by $1-x$ reduces the test to
$$
 -(x+z)<\frac{\rho}{4A}\{1+x+(1-x)(\rho-y)^2\}
 [w_-+w_+-2w_0+\sqrt3\,G(w_--w_+)] .
$$
The code checks this throughout. Initially, if $z_\theta(0)<0$ the difference $g-G$ has positive linear term. In case $z_\theta(0)=0$, use $(dg/d(1-x))_0=-(z+z_{\theta\theta})_0$ and the continuous limit of $K/(1-x^2)$ along the solution. The coefficient of $1-x$ in $g-G$ is $1+z(0)+2(dg/d(1-x))_0$, strictly positive by the displayed test at $x=1$.

At $x_0$ replace the forward graph by a piecewise linear minorant. At the dyadic knots take z rounded down minus $1-x_0$ and an interpolation allowance. On cells ending before $t=.5$, $|z_{tt}|=|4t(3+t^2)/(1-t^2)^3|<16$ for $-.171\le t\le.5$. Up to .831 it is below 500. The allowances are $3/N_s^2$ and $80/N_s^2$, respectively, using the larger allowance above .49. They exceed the chord error on lengths at most $1.001/N_s$ even with dyadic rounding.

For the backward start, use the [speed and entrance inequalities](Entry.md) up to the knot $t_b$ at the dyadic rounding of $-.03$. To its right a stationary polygon has nonpositive slopes, starting below $g_b(t_b)$, hence below z there and to the right. The program checks $CG_t<K$ on each such initial strip cell. Crossing the join from either side preserves the lower bound. Both polygons extend to smaller t at $x_0$ where those points are still inaccessible. Subsequent comparisons include $-1<t<t_{\max}$.

## 4. Checking the moving edges without following any physical orbit

Take one step from $x$ to $x_1<x$ in the affine clock $s=(x-x_{\rm current})/\beta$, $\beta=1-x^2$, $0\le s\le h=(x-x_1)/\beta$. The exact vector field for $(t,g)$ is $\lambda(C,K)$ with
$$
 1-2h\le\lambda=\beta/(1-x_{\rm current}^2)\le1 .
$$
Each knot $(t_i,g_i)$ moves on a straight line with velocity $(c_i,v_i)$ in s. Their horizontal order is checked at the two ends of the step and hence throughout. For a point on one edge let bars denote linear interpolation in its edge fraction. With m its instantaneous graph slope, the exact condition at contact is
$$
 \bar v + m (\lambda C-\bar c)<\lambda K.                          \tag{1}
$$
This follows by differentiating an interpolated moving edge. The two velocities of a corner agree because its trajectory is shared by the two edges.

For an edge of initial width d let Z be the larger absolute slope at the two times. The slope along the step is a ratio of two affine functions with strictly positive denominator, so $|m|\le Z$. Write M and W for upper bounds for the two absolute horizontal and vertical speeds of its knots, and gMax for the largest absolute height at the four space-time corners. The rectangular hull of the four corners encloses the whole moving edge as both coordinates are bilinear. The code evaluates K with interval arithmetic on this hull and $[x_1,x]$. A lower bound q for $\lambda K$ results by multiplying a positive lower bound by $1-2h$, leaving any nonpositive lower bound unchanged.

Here is the bound used for the other term. Write $C=b(t)x+c(t)g$ with $b=t(1-t^2)/(1+t^2)$ and $c=-(1-t^2)^2/(2(1+t^2))$. For $|t|\le1$ one has
$$
 |b|,|c|\le1/2,\quad |b'|\le1,\quad |c'|\le2,\quad |b''|,|c''|\le 16 .
$$
For example $b=2t/(1+t^2)-t$, $c=(3-t^2)/2-2/(1+t^2)$. The initial C along the edge differs from the interpolation of its initial endpoint values by at most
$3(1+\text{gMax})d^2+d|g_{i+1}-g_i|$
by the second derivative bound on the chord. Knot horizontal speeds approximate their initial C within the same checked dyadic allowance e (near $10^{-6}$). Moving by $hM,hW,h\beta$ in the three coordinates and allowing $|1-\lambda|\le2h$ gives
$$
 |\lambda C-\bar c|\le
  h[(3+2\text{gMax})M+W/2+\beta/2]+
  3(1+\text{gMax})d^2+d|g_{i+1}-g_i|+e .
$$
The C++ test calls this upper bound err. It accepts a step only if **both** vertical speeds on **every** edge are strictly below $q-Z\,\mathrm{err}$. This proves (1). A failed trial reduces one or both vertical speeds and repeats the whole step test. The step budget and the numerical choice of the proposed velocities do not enter the inequalities.


At the end of a step the lower graph is sometimes replaced by a smaller one. When a knot is deleted, both neighbouring heights are lowered by a common amount covering the positive excess of the chord over the old knot, as detailed in [Entry §3](Entry.md). The new chord is below the old polygon at all three abscissas, hence throughout. Insertions use downward-rounded chord interpolation. Both slope passes only lower individual vertices. Extensions or deletions on the right happen beyond $t_{\max}$, whose coverage at every step is tested. The leftmost knot stays at $t=-1$ because C vanishes there. The bounds on C hold also up to $t=1$.

Finally the sum of the two lower graphs at $x=0$ is piecewise linear. The program checks it at every knot of either graph on $[-1,t_{\max}]$ and at the right boundary. The sum is strictly positive, contradicting the vanishing sum of the two physical values. The proof covers $y=0$ and negative y at this shared section as well as positive y.

## 5. Arithmetic and scope of the test

The checker uses dyadics with denominator $2^{41}$ and signed 128-bit intermediates. Each interval endpoint is bounded in absolute value by $2^{59}$ in integer units. Integer division rounds outwards, even when a negative exact quotient gets one extra unit. Products use arithmetic right shifts on signed 128-bit values. The floating estimate of a square root is repaired on both sides by integer comparison. Mesh proposals use binary floating point. Their accepted positions are the resulting exact dyadics. In particular the proof uses the actual horizontal and vertical knot speeds recalculated from those positions, and not the proposed velocities before rounding.

The [commands, arithmetic margin and negative control](Entry.md) concern this exact pair of barriers.
