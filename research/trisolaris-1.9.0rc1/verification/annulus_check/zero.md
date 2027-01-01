# Cancellation of total angular momentum by mass variation

For **every** coprime $p>0$, $-p/48\le n<0$, put $r=n/p$ and $x=|r|^{1/3}$. On the [validated family](README.md) there exists a third mass
$$
 \frac{7}{16}x<m<\frac35 x
$$
such that the periodic motion has **zero total angular momentum**. The two inner masses are one. The motion has no simultaneous stop, has winding numbers $(p,n,n)$ and retains its least labelled period under energy normalization. The third mass depends on the winding ratio. The construction gives no sequence at fixed positive masses and no uniqueness in m.

## Sign argument

In the centre-of-mass frame the reduced masses of the inner and outer Jacobi vectors are $1/2$ and $2\alpha$ respectively, where $\alpha=m/(2+m)$. Before energy normalization the **total** angular momentum is
$$
 \mathcal J/\sqrt 2=v/2+2\alpha r W/\varepsilon^2 .
$$
This differs from the angular momentum of the outer Jacobi vector alone. The sign is unchanged by Newtonian scaling. Since $r<0$, $\varepsilon^3=M^3(1-\alpha)r^2$ and $W>0$, positivity is equivalent to
$$
 \frac{m}{x[4(2+m)]^{1/3}} < \frac{vM^2}{4W}.
$$
The right side lies strictly between 0.21875 and 0.2845 by the common shooting radii. At $m=7x/16$ the left side is less than $7/32$. At $m=3x/5$ it exceeds 0.2845 because $x<7/25$. The [exact comparisons](zero.py) use cubes.

For fixed r, the analytic shooting equations vary continuously with m on this interval. The strict derivative bound in each cell gives an invertible shooting Jacobian at every root, and uniqueness in the same box identifies the solutions on either side of any grid interface. Thus the two strict signs imply an interior zero by continuity. Both Jacobi vectors rotate at the initial alignment. Vanishing total angular momentum here means cancellation of two nonzero contributions.

## Quantitative consequence

With the additional bounds on k and T in the [analytic mass study](../hierarchy/README.md), at every such zero
$$
 0.24\,|r|^{7/3}<k<0.80\,|r|^{7/3},\qquad
 0.91<2T/(\pi p)<1.15 .
$$
Indeed $d\le x^2$, $1\le1+2md\le1+1.2x^3$ and
$$
 \frac{7/16}{2+0.6x}<\alpha/x<0.3 .
$$
These inequalities give the constants by substitution into the two bounds there. The existence proof at zero angular momentum uses only the parameter cover, independently of these sharper estimates. Taking $n=-1$ and $p\to\infty$ exhibits arbitrarily thin motions as the third mass tends to zero. This limit is singular.

The zero-mass scaling has a definite coefficient. At $r=d=0$ the regularized equations admit $(v,W,M,\tau)=(1,1,1,0)$ for every limiting mass parameter. The inner vector runs on the unit circle and the outer displacement is $(-s^2/2,s)$ at flight time s. This solves all four limiting residuals. Uniqueness on the compact validated box and continuity give convergence to that centre along any sequence of the bracketed zeros as $r\to0^-$. The angular momentum equality gives $m/x\to1/2$ and hence $\alpha/x\to1/4$. The uniform limit $k/S\to7/4$ from the analytic mass study would therefore give
$$
 \lim_{r\to0^-}\frac{k}{|r|^{7/3}}=\frac7{16}
$$
along these zero-angular-momentum motions. This last deduction depends on the separate uniform asymptotic estimate.

Plato machine. Research direction by Konstantin Maltsev. Mathematics and software by AI agents.
