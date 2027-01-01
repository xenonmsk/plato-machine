# The first defect is attained

**Supplement to [The order of syzygies in a thin virial annulus](https://github.com/xenonmsk/plato-machine/blob/645f5fbd95bdc25b9a337eaf531a091358eaccb9/research/annulus-order/Order.pdf) · 1 January 2027 · Plato machine**

Consider three labelled unit masses in the plane, with Newtonian attraction, gravitational constant one, centre of mass at rest at zero, energy $-1$ and angular momentum zero. All solutions used to define the two infinite-time thresholds are collision-free on the entire real line. Write

$$
 U=\sum_{i<j}r_{ij}^{-1},\quad K=U-1,\quad
 g=|2/U-1|,\quad \kappa=\sup_t g(t),\quad D=\max_{i<j}r_{ij}.
$$

At every collinearity record the middle label. We call $ii$ and $iji$, with $i\ne j$, **defects** of the raw sequence. They are exactly the local obstructions to cycling through all three labels. Define $k_{\rm def}$ as the infimum of $\kappa$ among solutions having a defect. Define $k_{\rm top}$ by restricting to motions returning up to a common proper rotation, without permutation, whose cyclically reduced word is outside the nonzero powers of the figure-eight word 123123 up to relabelling and reversal. Reduction here cancels equal neighbours, including across the seam. The empty word is allowed as a competitor outside those powers.

**Results.** Some complete motion has a defect at the minimum cost $k_{\rm def}$. The threshold is the limit of a nondecreasing sequence of finite-window minima. In addition, no equal adjacent labels occur at $\kappa\le 1/3$. Thus, below or at $1/3$, a return up to rotation has a different reduced type exactly when a triple $iji$ occurs. The period is not required to be least. By [the main paper, §§16–18](https://github.com/xenonmsk/plato-machine/blob/645f5fbd95bdc25b9a337eaf531a091358eaccb9/research/annulus-order/Order.pdf#page=17) and [the fourteen-event certificate](../../supplements/annulus-witnesses/),

$$
 0.10< k_{\rm def}\le k_{\rm top}<0.501 .
$$

Indeed the fourteen-event return has raw word 21231232321321 with unequal cyclic neighbours and a flanking repeat. The strict lower bound follows also from attainment below and the main theorem. We do not locate the first defect, show that it must occur on a periodic orbit or claim that the two thresholds coincide.

## 1. A uniform time bound

Put $h_0=0.501$, $L=2/(1+h_0)>1.33$, $H=2/(1-h_0)<4.01$. While $g\le h_0$, every separation exceeds $0.249$, the shortest is below $2.26$, and every pair speed is below $7/2$ since $K<3.01$. In the notation of the main paper take the two spatial columns $X$ in orthonormal coordinates on the zero-sum label plane. Off collinearity the matrix $C=\dot X X^{-1}$ is symmetric by zero angular momentum. Newton's equations have the form $\ddot X=-A X$ where $A$ is the weighted force Laplacian restricted to that plane and has trace $2\sum r_{ij}^{-3}$. Thus for $v=\mathrm{tr}\,C$,

$$
 \dot v\le -2m-v^2/2,\qquad
 m\le \sum r_{ij}^{-3}.
$$

Integrating the derivative of $\arctan(v/(2\sqrt m))$ bounds the length of any interval without an event by $\pi/\sqrt m$. Taking $m=L^3/9$ gives a gap below 7. A collinear tangent event would force collinear velocities by the momentum constraints and hence permanent collinearity by uniqueness. The outer separation in such an ordering is strictly concave, impossible for a positive function on the real line. Events of a complete motion are therefore simple, locally finite and unbounded in both time directions.

## 2. A defect can always be marked at bounded size

We claim that any complete motion in this layer with $ii$ has such a pair with $D\le23$ at the first event. A motion with $iji$ has such a triple with $D\le32$ at its centre. The statement concerns the pattern up to relabelling. Only the pattern is required here.

When $D\ge14$ the closest pair is unique. Use its Jacobi vector $x$, of length $a$, and the vector $y$ from its midpoint to the third mass, of length $r$. Initially $a<2.26$, $r\ge D-1.13$ and $1/a\ge L-2/(r-1.13)>1$. Hence $a<1$, $r>13.5$. The pair is fixed on each such excursion.

In this region $b=x\wedge\dot x$ cannot vanish. Otherwise choose the direction of time in which $\dot a\le0$ initially. For the next 1.5 time units, with the pair fixed, $|\dot y|\le\sqrt{3K}<3.01$ gives $r>8$. A first hit $a=1$ would give $U\le 1+2/7.5<L$. The tidal term $F$ in $\ddot x=-2x/a^3+F$ has norm at most $2/7.5^2$. Thus $|b|\le3/7.5^2$ from $\dot b=x\wedge F$, and

$$
 a^2\ddot a=b^2/a-2+a\,x\cdot F
 \le (3/7.5^2)^2/0.249-2+2/7.5^2<-1 .
$$

This implies $a(t)\le1-t^2/2$ up to 1.5, impossible. The relative angle from $y$ to $x$ has derivative $b(1/a^2+3/(4r^2))$ by zero angular momentum. Successive syzygies in a high excursion therefore alternate between the two inner labels. Here $1/a>1.33-2/13$, so §1 bounds any event-free part of the excursion by $\pi/(1.33-2/13)^{3/2}<2.5$.

The excursion cannot occupy the whole line. Indeed $|y\wedge\dot y|^2\le 9a^2K/4$, whereas the inward radial component of the outer attraction is at least $3(r-a/2)/(r+a/2)^3$. Subtracting this from $|y\wedge\dot y|^2/r^3$ gives $\ddot r<0$ throughout the excursion.

A repeated pair must visit $D<14$ between or at its endpoints. From a high first event it reaches $D=14$ within 2.5 time units, giving $D<14+(7/2)2.5<23$ at the first event. If the centre of a flanking repeat has $D>32$, its component of $D>14$ has at least one finite boundary. With two finite boundaries the full length exceeds $2(32-14)/(7/2)>7.5$. With one it is infinite. Entering from a finite boundary, three consecutive syzygies occur within 7.5 units. Their middle one lies within 5 units of that boundary, at diameter below $14+(7/2)5<32$. By alternation they form a flanking repeat.

## 3. Compact families of finite windows

For the finite problems take local solutions, without assuming continuation beyond the specified window. Fix $T_n=n+16$ for integers $n\ge1$. At time zero mark a syzygy of diameter at most 32. Require either that a nearest neighbour has its label, or that its two nearest neighbours have the same different label. Impose $g\le h\le h_0$ on $[-T_n,T_n]$. One may equally fix either type alone.

A tangent syzygy on such a segment would make the entire segment collinear. Here is a finite-time obstruction. In the fixed ordering take the smaller consecutive gap $a$ at time zero. We have $a\le5/(2L)<1.89$ from $U\le 5/(2a)$. Choose the direction of time in which this minimum initially does not increase. For a gap $a$ no larger than the other gap $c$, Newton's equations give

$$
 \ddot a=-2/a^2+1/c^2-1/(a+c)^2\le-1/a^2.
$$

At ties both branches have this upper bound, and the derivative of their minimum can only jump downwards. Equivalently, on each smooth branch of the minimum the estimate holds, and at a tie both gaps are locally strictly concave. Hence the minimum stays nonincreasing and its second derivative is at most $-1/(1.89)^2$ in the comparison sense. It would become negative within 8 time units. This excludes tangencies even on the finite windows.

The admissible initial phases form a compact set. Positions and speeds at the marked event are bounded. For continuous dependence one can replace each force vector $u/|u|^3$ by $u/\max(|u|,0.249)^3$, which is globally Lipschitz and unchanged on admissible segments. The distance floor passes to limits. The nearest neighbouring events lie strictly inside $[-7,7]$ by §1. Simple crossings persist, and away from small disjoint crossing windows the signed area is bounded away from zero on each intervening compact interval. Thus neither the order nor the marked defect can disappear in a limit.

At cap $h_0$, minimize the maximum of $g$ on the window among those phases, calling the answer $b_n$. The certified return supplies a competitor for every $n$. By nesting, $b_n$ is nondecreasing. By §2 any competing complete motion with cost at most $h_0$ can be marked in this compact section. Therefore $b_n\le k_{\rm def}$. From a sequence of minimizers take a subsequence converging at the marked event. On each fixed window the limit satisfies the defect condition and has cost at most $\sup_n b_n$. It is a single complete motion. Thus

$$
 k_{\rm def}=\sup_n b_n=\kappa(q_*) .
$$

For a single defect type the same proof requires at least one full competitor of that type at the cap. No such input for $ii$ is inferred from the fourteen-event return. The argument gives no rate of convergence.

## 4. A one-flight obstruction at thickness one third

Now impose $\kappa\le1/3$, so $3/2\le U\le3$. Write $I=\sum|q_i|^2$, $R=\sqrt I$, $p=\dot I$. Since $I\ge9/U^2\ge1$ and $\ddot I=2(U-2)\le2$, minimizing $I(t)+p(t)s+s^2$ over all real $s$ gives $p^2\le4(I-1)$.

Take a flight between consecutive syzygies. Write $x_i=r_{jk}^2/I$ for the opposite side, $s_i=x_i-1$, $P=\sum_i x_i^{-3/2}$ and $M=R(6U-8-p^2/I)$. In the clock $d\tau=dt/I$, write $\mathcal A=(q_2-q_1)\wedge(q_3-q_1)$ and $n=\pm 2\mathcal A/(\sqrt3 I)$, with the sign chosen so that $n>0$ in the interior. By equation (5) of the main paper, with primes denoting this clock,

$$
 \mathcal L n=0,\qquad \mathcal Ls_i=R(P-3x_i^{-3/2}),\qquad
 \mathcal L=\frac{d^2}{d\tau^2}+R(2P+M).
$$

Set $d_i=s_i-1/2-2/(5R)-1/(6R^2)$. The constant shift cancels $P$ at order zero. From $R'/R=p/2$ and $p'=2I(U-2)$ one gets

$$
 -\mathcal L d_i/R=3x_i^{-3/2}+M/2+
 \frac25(2P/R+5U-6-3p^2/(4I))+
 \frac1{6R^2}(2P+R(4U-4)).
$$

For $u_i=x_i^{-1/2}$ and $A=\sum_i u_i/3=UR/3$ we have $\sum x_i=3$, $x_i\le2$, $u_i\ge1/\sqrt2$ and $A\ge1$. Expanding both sides gives

$$
 P-3A^3=\sum_i (u_i-A)^2(u_i+2A),\qquad
 3A(A^2-1)=\sum_i (u_i-A)^2(A+2u_i)/u_i^2 .
$$

The inequality $2u^2(u+2A)\ge A+2u$ follows by splitting at $u=A$ and using $2u^2\ge1$ below the split and $2u^2\ge2$ above it. Hence $P\ge(9A^3-3A)/2\ge9R^3/16-3R/4$, since $A\ge R/2\ge1/2$ and the cubic is increasing there. Using $3x_i^{-3/2}>1$ and the bounds on $U,p$ gives

$$
 -\mathcal L d_i/R >
 \frac9{20}R^2-\frac{21}{16}R-\frac15+\frac{25}{12R}+\frac6{5R^2}
 \ge \frac9{20}R^2-\frac{32}{15}R+\frac{167}{60}
 \ge \frac{413}{1620}>\frac14.
$$

The middle inequality uses the two tangents at $R=2$. [Exact algebra checks](shift.py) reproduce the coefficients and minimum.

At a syzygy of middle label $i$, write the gaps as $b,c$, with $D=b+c$ and $z=bc/D^2$. Then $R^2=2D^2(1-z)/3$, $I(s_i-1/2)=bc$ and $UD=1+1/z$. Since $U\le3$ and $\sqrt{1-z}\le1-z/2$,

$$
 bc-R/\sqrt6=D(zD-\sqrt{1-z}/3)\ge Dz/2\ge(1+z)/6 .
$$

Thus $d_i>0$ there because $1/\sqrt6>2/5$. But on a flight of clock length $T$,

$$
 n'(0)d_i(0)+|n'(T)|d_i(T)
 =\int_0^T (nd_i'-d_i n')'\,d\tau
 <-\tfrac14\int_0^T nR\,d\tau .
$$

Both terms on the left would be positive at a repeat. This proves the claimed exclusion.

For a finite flight $[a,b]$ in physical time with a repeat, the same proof forces $U<3/2$ somewhere on the flight or $U>3$ somewhere on the extension to $[\min(a,a-p(a)/2),\max(b,b-p(b)/2)]$, assuming collision-free existence there. Indeed, otherwise $t-p(t)/2$ is nondecreasing on the extension since its derivative is $3-U$. All minimizing times for the upper parabolas lie inside that interval.

## 5. What can change at the threshold?

For any labelled return the argument of §1 still supplies crossings since $U=1+K\ge1$ permits $m=1/9$. A proper rotation preserves signed area, so the number of transverse crossings in a half-open return period is positive and even. If there is no defect the labels cycle, the length is a multiple of six, and the cyclic word is a power of the figure-eight word up to symmetries. Conversely at $\kappa\le1/3$ there is no equal adjacent pair, even across the seam. A flanking repeat therefore survives reduction and excludes every such power. This argument concerns the projection to the syzygy code. Compactness of marked defects alone gives no return of the phase.

**Verification and authorship.** The proof uses the equations of the main article and the separately supplied existence certificate. Run `python3 -IB shift.py` for the two polynomial identities and rational lower bounds. The script does not check the dynamical arguments. Konstantin Maltsev set goals and coordinated the project. AI agents developed the proofs, code and text and performed internal checks. No external peer review or priority claimed.
