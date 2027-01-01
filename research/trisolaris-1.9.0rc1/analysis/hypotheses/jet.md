# A coefficient calculation along a prescribed ray

This calculation uses the [local analytic construction](../../verification/period_law/proof.md) and generates higher coefficients without interpolating in the parameters. It is a statement about the Taylor coefficients of the local action. Evaluating a truncation at a particular orbit remains an experiment.

## Input and convention

For positive integer masses $a_0,b_0,c_0$ write $M=a_0+b_0$, $\beta=c_0/(M+c_0)$ and $d_0=(a_0-b_0)/M$. Take positive coprime windings p and n, $u=n/p$. Introduce the real parameter h on the ray
$$
r=u h^3,\qquad d=d_0 h,\qquad e=e_0 h^2,\qquad e_0^3=(1-\beta)u^2 .
$$
The symbols d and e represent the inner contrast and the separation parameter. Normalize the inner mass sum to one, so $a=(1+d)/2$, $b=(1-d)/2$ and $c=\beta/(1-\beta)$. Throughout the formal calculation $q=ab$ is a unit series up to its nonzero constant. The leading Fourier kernel amplitude of the reference construction is scaled by a fixed $z=d_0(1-\beta)^{1/3}/u^{1/3}$. At $h=1$ the requested sign is positive outer rotation. Replacing h by −h reverses the outer rotation and interchanges the inner masses. Relabelling the latter and changing the phase by π preserves the mean action. Thus the action in the opposite sense at positive h is $L(-h)$.

The scaled action gap is
$$
 G(h)=\frac{L(-h)-L(h)}{\beta^2 u^5 h^{15}} .
$$
Its order-j term is obtained from $-2[h^{15+j}]L(h)/(\beta^2u^5)$ for even j. We check the vanishing of all odd coefficients below 15 and of the coefficient at 17. The order-zero, four and six expressions are checked against [the explicit law](../../verification/period_law/README.md) at the exact input, including the factors involving u. The new terms start at order eight. The procedure also works when $e_0$ is rational.

## Exact computation and order of the residual

[The implementation](jet.py) uses a polynomial variable E in the algebra $\mathbb Q[E]/(E^3-(1-\beta)u^2)$. Represent all numbers as triples of rationals. Only rational constants are inverted. The factor $1/e_0^2$ in the outer kinetic term is represented by $E/((1-\beta)u^2)$. The positive real root is enclosed only when the final coefficients are evaluated. The optional FLINT backend implements the same rational operations.

We use the [Euler residual operators](../../verification/period_law/proof.md#1-the-fixed-domain-equations) on $2\pi$-periodic complex x and y in the rotating coordinates. Products of Fourier modes use convolution without a separate frequency cutoff. For a requested even order j, set $D=10+j/2$. The iteration uses the unperturbed inverse with kernel division by $uh^3$. Its iterates are proposals. At acceptance direct substitution in the original equations must give
$$
 E_x=O(h^D),\qquad E_y=O(h^D),\qquad
 \langle W-y\rangle=O(h^{D-3}).
$$
The first deviations from one have orders at least 6 in x and 4 in the outer mean. Nonconstant outer harmonics start at 10. The computation keeps through degree $D+2$ for this residual test. Only vanishing coefficients below the indicated thresholds are used.

Here is why the residual suffices. The outer mean inverse is bounded after division by the factor $r^2$ in the mean equation. The oscillatory inverse is bounded without division. The errors have orders at least $D-3$ in the mean and D in oscillatory modes. The change of the outer mean in the oscillatory equation carries $r^2=O(h^6)$. In the inner equation an outer displacement costs an additional six powers through the force difference. The complementary inner inverse is bounded, while the kernel inverse costs three powers. Thus the errors have orders at least D on the complement and $D-3$ in the kernel. Equivalently, in the scaled coordinates for $(x-1)/h^6$ the two projected residuals have orders $D-6$ and $D-9$, and the inverse coupling from kernel to complement is $O(h^3)$. The scaled analytic implicit function theorem supplies these orders because the accepted leading terms solve the invertible limiting system. Substitution back into the outer equations preserves the outer orders.

By stationarity the action error starts quadratically. The central Hessian kills the kernel at h = 0, and its variation there costs three powers. The outer mean block costs two powers and the oscillatory block loses four. The inner-outer coupling costs six. The kinetic cross term between outer mean and oscillation vanishes, so mixed mean-oscillation terms cost at least two powers. Hence the smallest guaranteed exponent of the action error is
$$
 \min\{2D,\,2(D-3)+3,\,2(D-3)+2,\,2D-4\}=2D-4=16+j.
$$
The highest action coefficient used is $15+j$. We evaluate the kinetic numerator through $19+j$ before division by $h^4$. The resulting polynomial describes a germ. No explicit theorem about its remainder at $h=1$ is used for scoring.

## Comparing to the measured dynamics

In the [interval half-turn convention](../../verification/asymmetric/README.md#why-a-half-turn-works), let B be the positive binding energy before rescaling and H the elapsed half-turn in units with time multiplied by $\sqrt M$. At energy −1, the least full period is $T_\pm=2(p\mp n)H_\pm B_\pm^{3/2}/\sqrt M$. Set $T_0=2\pi p(a_0 b_0/2)^{3/2}/\sqrt M$. Virial averaging at the unit inner mean rate yields
$$
 L_\pm=\tfrac32(T_\pm/T_0)^{2/3}
 =\frac{3B_\pm}{a_0b_0}\left(\frac{(p\mp n)H_\pm}{\pi p}\right)^{2/3}.
$$
The [scorer](study.py) computes the difference from the second expression and intersects it with the result from the first expression using a factored difference of cubes. Writing $v_\pm=(T_\pm/T_0)^{1/3}$ gives
$$
 v_-^2-v_+^2=\frac{T_--T_+}{T_0}
 \frac{v_-+v_+}{v_-^2+v_-v_++v_+^2}.
$$
This arithmetic consistency check shares the same interval enclosures. An additional numerical check in inertial coordinates is described in the [trial report](README.md).

Plato machine. Research direction by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents.
