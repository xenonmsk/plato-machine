# Meridional comparison on the side returning to the central event

Use the [shape identities](../../../research/annulus-order/Order.pdf) with $Q=\sqrt I$, $p=\dot I$. Order the three normalized squared sides $x_l=r_{ab}^2/I$ by opposite labels and set $z_l=x_l-1$. Write the three indices here as $0,1,2$ with 0 the label omitted from the triple and 1,2 the other two in either order. Then
$$
 z_0=x,\qquad z_1=-x/2+\sqrt3\,y/2,\qquad z_2=-x/2-\sqrt3\,y/2 .
$$
The signed normalized area $n$ gives $s=(x,y,n)$ with $|s|=1$. Put $w_l=x_l^{-3/2}$, $P=\sum w_l$, $f=\sum x_l^{-1/2}=QU$, and $K=(2P+6f)Q-8Q^2-p^2$. The equations are
$$
 z_l''+Kz_l=Q(P-3w_l),\qquad n''+Kn=0,\qquad
 v^2=|s'|^2=8Q(f-Q)-p^2.
$$
Equivalently $s''+Ks=4Q\nabla f$ with $f$ considered independent of $n$ in ambient space. These identities follow by differentiating the quadratic shape coordinates and using zero angular momentum. In particular $v^2\le8Q f(1-1/H)$ for $H=4.01$ by $Q=f/U$.

On either open flight choose the sign so $n>0$. For any difference $d=z_a-z_b$,
$$
 (nd'-dn')'=3Qn(w_b-w_a)
$$
has the sign of $d$. When the endpoint signs of $d$ are opposite there is exactly one zero, simple, and the Wronskian has that crossing direction throughout. For a positive-to-negative crossing the Wronskian first increases and then decreases, with a negative value at the zero. Two interior zeros would contradict its derivative sign on the intervening sign interval, and double zeros contradict linear uniqueness using the smooth divided difference. The same argument applies from any interior start to an endpoint.

Along side 1 in [the proof](README.md), take the shortest pair as side 2 in these local coordinates. Here $L\ge0$, with possible equality at the endpoint. The moment of the shortest pair never vanishes. We write
$$
 X=\cos\beta,\quad Y=\sin\beta\cos\theta,\quad n=\sin\beta\sin\theta,\quad
 k=\sin\beta\,\theta'/v,\quad \ell=k\sin\beta .
$$
On the descent to the first turn $c$, $\beta'=-v\sqrt{1-k^2}$ and $0<k<1$ up to $k=1$ at the turn.

Projecting the shape equation tangentially gives $(\sin^2\beta\,\theta')'=4Q f_\theta$ and $v v'=4Q f'$. Consequently, along the descent,
$$
 \frac{d\log\ell}{d\beta}=\frac{4Q}{v^2}
 \left(-f_\beta-\frac{\sqrt{1-k^2}}{k}\frac{f_\theta}{\sin\beta}\right).
$$

In these coordinates
$$
 f=(1-X)^{-1/2}+(1+X/2+\sqrt3Y/2)^{-1/2}+(1+X/2-\sqrt3Y/2)^{-1/2}.
$$
We bound the parentheses below by
$$
 R=\sin\beta\left(f_X-X\,f_Y/Y\right).
$$
Indeed their difference from $R$ is $(f_Y/\cos\theta)\sin\theta\,[\sqrt{1-k^2}\cos\theta/k+X\sin\theta]$, nonnegative since $f_Y/Y\ge0$ and the bracket equals $L/(vk)$. At $Y=0$ take the continuous limit.

At fixed $X\ge0$ the derivative $f_X$ decreases and $f_Y/Y$ increases as $|Y|$ increases, by the even positive power series for the sum of the two shifted terms and for the corresponding inverse three-halves powers. The nearest-side restriction gives $|Y|\le\sqrt3 X$ and the unit sphere gives $|Y|\le\sin\beta$. At $|Y|=\sqrt3 X$ one has $R=0$ by direct substitution for $0<X\le1/2$. For $X\ge1/2$ the minimum therefore occurs at $|Y|=\sin\beta$ and is $-F'(\beta)$, where $F(\beta)=f(\cos\beta,\sin\beta)$ is the collinear value. It is decreasing on $(0,\pi/3)$ and $F(\pi/3)=5/\sqrt 2$. Indeed with $t=\tan(\beta/2)$,
$$
 F=\sqrt{(1+t^2)/2}\left(1/t+\frac{4\sqrt3}{3-t^2}\right).
$$
This is log convex in $\log t$ since each factor is so, the second by the positive convergent series of monomials. Its derivative vanishes at $1/\sqrt3$. Denote by $F_c$ the function made constant from $\pi/3$ onwards. It retains log convexity in $\log t$. We have shown $R\ge0$ and $R\ge-F'(\beta)$ below $\pi/3$, where also $f\le F(\beta)$.

Let $\gamma=401/602$. Integration backwards from the turn gives
$$
 \ell(\beta)\ge \sin c\left(\frac{F_c(c)}{F_c(\beta)}\right)^\gamma
 =:m(c,\beta).
$$
Here $4Q/v^2\ge\gamma/f$. See the [angular budget](README.md) for the upper bound on $\ell_1$ under each of the two hypotheses. The integral may include the endpoint if the turn occurs at the syzygy. All lower sums stop strictly before the singular endpoint or use the lower step value.

## Directed lower sums

In this calculation only, set $s=\tan(c/2)$ and abbreviate $F(2\arctan t)$ by $F(t)$, likewise for $F_c$. Write $k_{\rm lo}=m(c,\beta)/\sin\beta$.

Every ratio $A$ used to lower-bound $m$ lies between 1 and 100. We use the increasing minorant
$$
 A^\gamma\ge A^{2/3}(1001-A)/1000,
$$
by $\gamma\ge2/3-.001$, $\log A\le A-1$ and the tangent bound for the exponential. The code clips lower bounds to 1. The square roots and cube root are rounded down by checked integer inequalities. The unit is $10^{-12}$.

On a strip $a\le s\le b$, put $\ell_*=\sin(2\arctan a)[F(b)/(5/\sqrt2)]^\gamma$ with downward rounding and the indicated power minorant. Then $\ell_1\ge\ell_*$. The checker uses $n_0\ge m_*=\min(2\ell_*,\ell_*+.365)$, rejecting the strip if $m_*>1$. Otherwise it takes $r_*=\sqrt{1-m_*^2}$ rounded upwards and $t_*=\sqrt{(2-r_*)/(2+r_*)}$ rounded downwards. This gives $\tan(\beta_0/2)\ge t_*$. The starting angle bound uses the arcsine series in [the proof](README.md).

For the integral put $t=s z$ with $z=1+w^2$. Then $d\beta/\sin\beta=dz/z$. On each interval $z_-\le z\le z_+$ of the grid $w=j/N$, retain only intervals with $b z_+\le t_*$. Lower-bound the sine ratio by
$$
 \frac{\sin c}{\sin\beta}=\frac{1+s^2 z^2}{z(1+s^2)}
 \ge \frac{1+a^2 z_+^2}{z_+(1+a^2)} .
$$
It increases in $s$ and decreases in $z$ while $s z\le1$. Also
$$
 \frac{F(s)}{F_c(sz)}\ge\frac{F(b)}{F_c(b z_-)}
$$
by log convexity in $\log t$ and nonincrease. Round the denominator argument down. Use the resulting lower bound for $k_{\rm lo}$ in the increasing integrand and multiply by $(z_+-z_-)/z_+$. A lower bound at least one for $k_{\rm lo}$ on a positive-length interval already contradicts $k<1$ in the interior. All discarded contributions are nonnegative.
