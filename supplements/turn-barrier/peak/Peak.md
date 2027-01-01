# The complete peak obstruction at 9/50

Equal unit masses in the plane, $G=1,E=-1,J=0$ and centre of mass fixed at zero. Put $R=\sqrt I$, $I=\sum|q_i|^2$, $L=100/59$, $H=100/41$. The inequalities $L\le U\le H$ are precisely the thickness cut $9/50$. We assume a complete collision-free motion with these bounds. There is no assumption on symmetry, periodicity or incidence of the three letters.

**Theorem.** If $\sup R\le3$, then $\sup R<2.237$. We use an exact lower bound on the restoring term of a normalized side, then integrate the potential deficit on the *same* descending branch. We use the [normalized side identities](../../../research/annulus-order/Order.pdf) and bound the potential deficit and the available time on each part of the same branch.

## One peak and its short side

In a closed row of [peak.py](peak.py) suppose $b\le \sup R\le B$. Time translation and compactness give a complete limit with $R(0)=\sup R$ of the original motion and $R\le B$ throughout. This needs only the given upper radius, the distance floor $1/H$ and the speed bound from energy. The limit need not contain any particular word. It suffices to contradict its existence. At the maximum, $\dot I=0$ and $U\le2$ by $\ddot I=2(U-2)$. At every instant $p=\dot I$ satisfies
$$
 p^2\le4(2-L)(B^2-R^2)
$$
by maximizing the lower parabola in either time direction.

Write $x_i=r_{jk}^2/I$, $f=UR=\sum x_i^{-1/2}$. These three squares sum to 3 and none exceeds 2. At most one is strictly below $1/2$. When all are at least $1/2$, convexity on their simplex gives $f\le5/\sqrt2$. For a square $1-y<1/2$ one has
$$
 f_0(y)=(1-y)^{-1/2}+2(1+y/2)^{-1/2}
 \le f\le
 F(y)=(1-y)^{-1/2}+\frac{2\sqrt{3(1+y)}}{1+2y}.
$$
Fixing the short pair and inertia fixes the other Jacobi radius. The other squares have mean $1+y/2$ and largest possible difference at collinearity. The formulas follow by convexity. Both bounds increase for $1/2\le y<1$. For the upper one this follows also from the collinear formula $f^2=2(1-z)(1+1/z)^2/3$, where $z=\lambda(1-\lambda)$ and $\lambda$ is the shorter fraction of the full span, with $1-y=3\lambda^2/(2(1-z))$.

The row chooses $c>1/2$ and $D>F(c)/L$ with $D<b$. While $R\ge D$, exactly one selected square is $1-y$ with $y>c$, with a fixed identity by continuity. The symbol D here is a **radius cutoff**, not a diameter. At the peak $\rho=y(0)<Y$ by $f_0(Y)>2B$. Orient time so $y'(0)\le0$, using primes for $d\tau=dt/I$.

## Restoring coefficient

By the normalized side equation of Sandwich §1,
$$
 -y''/y\ge R(6f+g(y)-8R)-p^2,\quad
 g(y)=\frac2y\left(\frac{1+2y}{(1+y/2)^{3/2}}-\frac1{\sqrt{1-y}}\right).
$$
Indeed, the two other inverse cubes enter with coefficient $R(1+2y)/y$ and have their smallest sum at equal squares. The function in parentheses is concave, vanishes at zero and hence has decreasing ratio to y. For a strip $a\le y\le e$ use $F_*=f_0(a)$ and $g_*=g(e)$ rounded down. The entire right side is at least
$$
 2LR^2 +g_*R +6R(F_*-LR)_+-4(2-L)B^2.
$$
This follows by the peak parabola and $f\ge\max(F_*,LR)$. The expression is concave before $F_*/L$ and increasing afterwards on $[D,B]$ since $4LD+g_*>0$. It suffices to check D and the kink clamped to $[D,B]$. The minimum over all strips of width $1/5000$ from c to Y yields the positive row constant K. Starting with nonpositive derivative, y decreases strictly and cannot exit through Y. It must reach the cutoff $R=D$ in finite physical time T, otherwise $y''\le-Kc$ on an infinite clock interval. At this arrival y is still above c.

## Contradiction on the entire row

Since $-y''\ge Ky$, integration gives $(y')^2\ge K(\rho^2-y^2)$. Put $y=\rho-(\rho-c)v^2$. The system reaches D at $v<1$ and
$$
 dt/dv\le 2B^2\sqrt{\frac{1-c/\rho}{K(2-v^2(1-c/\rho))}} .
$$
The bound extends by one-sided limits even at zero initial velocity. The exact virial loss is
$$
 b^2-D^2\le I(0)-D^2=2\int_0^T(T-t)(2-U(t))\,dt .
$$
For each thousandth-wide bracket $l\le\rho\le h$ from c to Y and each step $v\in[(i-1)/n,i/n]$ set $d_i$ to the upper bound on $dt/dv$ at $h,i/n$ divided by n. It bounds every portion of that step by monotonicity. There
$$
 (2-U)_+\le r_i=\left(2-\max\{L,f_0(l-(l-c)i^2/n^2)/B\}\right)_+ .
$$
The total loss is at most $\sum_i r_i d_i(d_i+2\sum_{j>i} d_j)$. The diagonal term integrates the triangular kernel within that step. Missing and partial steps can only increase the bound when replaced by the full nonnegative allowances.

The [exact replay](peak.txt) uses rational endpoints and integer square roots rounded outwards at denominator $10^{10}$. No floating approximation or trajectory sample enters. Each row has strictly positive $b^2-D^2$ minus the worst estimated loss, the least margin being greater than .043. The twelve contiguous rows cover $[2.237,3]$. Run with assertions enabled.

~~~sh
python3 -IB peak.py
~~~

With [the exterior comparison](narrow.md), this forces $\sup R<2.237$ on each complete motion in the layer. The [angular barrier](../barrier/Entry.md) excludes an $iji$ in that range.
