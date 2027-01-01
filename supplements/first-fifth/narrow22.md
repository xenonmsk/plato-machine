# Inertia below three through thickness 11/50

Let a complete collision-free planar Newtonian trajectory of three unit masses have barycentre at rest at zero, E=−1, J=0, G=1. If
$$
 L=100/61\le U\le H=100/39
$$
throughout, or equivalently $\sup|2/U-1|\le 11/50$, then
$$
 \boxed{\sup\sqrt I<2.94},\qquad I=\sum|q_i|^2 .
$$
No input about diameter, order of syzygies, recurrence, a separate inertia floor, or a numerical orbit is needed. The last exclusion couples the peak phase of the pair to the incoming core arc on the same leg. It also retains the dependence of both terms in the virial bound on the same angular momentum.

## 1. Distance and speed conventions

Take a shortest pair at the instant in question. Write x for its separation vector, y from its midpoint to the third mass, $a=|x|$, $R=|y|$, $u=x\cdot\dot x$, $b=x\wedge\dot x$, $j=y\wedge\dot y=-3b/4$. Keep these labels on the radial arc. In physical time,
$$
 I=a^2/2+2R^2/3,\qquad \dot I=u+4R\dot R/3,\qquad \ddot I=2(U-2).
$$
Write $V=U-1/a$, $V_+(r,A)=2r/(r^2-A^2/4)$. On $R>a/2$,
$$
 2/\sqrt{R^2+a^2/4}\le V\le V_+(R,a).
$$
These are the extremal orientations by convexity. The positive binary binding variable is
$$
 E_b=1/a-|\dot x|^2/4=1-V+\dot R^2/3+j^2/(3R^2),
 \qquad u^2+b^2=4a-4E_b a^2.                                \tag{1}
$$
In particular $u^2+b^2\le1/E_b$ whenever $E_b>0$. Put $P=2.45$, $A_0=1.35$. Initially $a\le3/L=1.83$. If $R\ge3$, then $a<A_0$ by $1/A_0+V_+(3,1.83)<L$. This persists on the component above P since $1/A_0+V_+(P,A_0)<L$. Throughout this component the pair is uniquely shortest since $R>1.5a$.

For $R\ge r\ge P$, $a\le A\le A_0$ write $c=A^2/4$ and $K_f(r,A)=r/(r^2-c)^2$. The estimates used below are
$$
 -3(R^2+c)/(R^2-c)^2\le\ddot R\le-k(r)/R^2,\quad
 k(r)=3-\frac9{16r(1-V_+(r,A_0))}-\frac{9A_0^2}{8r^2}>0,        \tag{2}
$$
$$
 \ddot x=-2x/a^3+F,\qquad x\cdot F\ge-a^2 K_f(r,A),\quad
 |\dot b|\le1.5a^2 K_f(r,A).
$$
Indeed, the sum of magnitudes of the outer attractions is maximized at collinearity. The exact radial equation is $\ddot R=j^2/R^3-3\Phi/R^2$, where $\Phi$ is the average of $(1+z)(1+2z+s)^{-3/2}$ at $z=\pm(x\cdot y)/(2R^2)$, $s=a^2/(4R^2)$. The second derivative has numerator $9+3z-6s>0$ over $(1+2z+s)^{7/2}$ for $|z|\le\sqrt s<.3$. Thus $\Phi\ge1-1.5s$ and (1) gives (2). The bound k increases. To obtain the inner force bounds integrate the negative derivative of $z/|z|^3$ along $y+t x$, $|t|\le1/2$. Its least eigenvalue is minus the inverse cube, and its off-diagonal entries in an orthonormal basis have magnitude at most 1.5 times the inverse cube. The integral of the inverse cube is maximized at collinearity and bounded by $K_f$.

## 2. Selecting a stationary radial peak

Jensen gives $I\ge I_*=9/H^2$. The upper bound on $\ddot I$ and minimization of its integrated quadratic on the full real line give
$$
 \dot I^2\le4(H-2)(I-I_*).
$$
Hence $\sqrt{I-I_*}$ is Lipschitz with constant $\sqrt{H-2}$, also at zeros by adding a positive constant inside the square root and passing to the limit.

If $R\ge10$, choose the direction with nonpositive derivative. By (2) the descent reaches 2.5 in finite time. Beginning with zero as a lower bound Z on $\dot R^2$ at 10, update through each tenth $[l,r]$ by $Z\gets Z+2k(l)(1/l-1/r)$. This is (2) integrated on descent. Between 4 and 2.5 the sum of $.1/\sqrt Z$ using Z before each update is less than 1.443. But the drop of $\sqrt{I-I_*}$ is at least
$$
 \sqrt{32/3-I_*}-\sqrt{2(2.5)^2/3+A_0^2/2-I_*}>1.12>1.443\sqrt{H-2}.
$$
Thus the starting radius is below 10. Consequently any proposed $R\ge3.40$ leads on the same component to a stationary peak $3.40\le M<10$, since acceleration is bounded strictly below zero on the compact radial range up to 10. Both sides descend to P. This uses no prior compactness assumption.

## 3. Peak oscillator for small and large peaks

Take a peak bracket $[m,n]$, $r=m-\delta>P$. Cap a above r by starting with $A=A_0$ and iterating $A\gets\min(A,1/(L-V_+(r,A)))$ five times with upward rounding. Integrating the lower bound in (2) gives $\dot R^2/3\le V_+(R,A)-V_+(M,A)$ on either side while $R\ge r$. Put
$$
 q=1-V_+(n,A)+V_+(r,A)-2/\sqrt{r^2+c},\qquad c=A^2/4.
$$
Since $V_+(R,A)-2/\sqrt{R^2+c}$ decreases with R, $1+\dot R^2/3-V\le q$. From (1),
$$
 E_b\le q+\frac3{16r^2 E_b},\quad
 E_b-x\cdot F/4\le B:=\frac{q+\sqrt{q^2+3/(4r^2)}}2+cK_f(r,A).
$$
Here B can be rounded upwards. Writing $d\tau=dt/a$ and using primes for that clock yields
$$
 a'=u,\qquad a''=2-4E_b a+a x\cdot F\ge2-4Ba .                \tag{3}
$$
Let $F_*=3(r^2+c)/(r^2-c)^2$ bound inward acceleration.

**Quarter turn.** For $3.40\le M\le4.96$ the script verifies $B<1/(2A)$ and $F_*\pi^2 A^3/16<\delta$ on 156 brackets of width .01. The offsets are .26, .15, .08, .056 with switches at 3.80, 4.30, 4.70. Take $\nu^2=2/A$ and choose the direction with $u(0)\ge0$ at the peak. The segment up to $\tau=\pi/(2\nu)$ is available, since its physical time is at most $A\pi/(2\nu)$ and the displacement bound prevents exit to r. By (3), $a''+\nu^2a>2$, hence the positive sine kernel gives $a(\pi/(2\nu))>2/\nu^2=A$. This excludes that peak.

**Both half turns.** For $4.96\le M\le10$ use brackets of width .04 and $\delta=.275$. The script checks $F_*\pi^2 A^2/(8B)<\delta$, so $|\tau|\le\pi/(2\sqrt B)$ is available. The comparison (3) on each side gives
$$
 (1-2Ba_0)^2+B u_0^2\le(2BA-1)^2
$$
by maximizing the lower harmonic solution over both half turns. The right radius $2BA-1$ is positive on the tested brackets. At the peak (1) and $E_b(0)\le B$ then imply
$$
 b_0^2\ge4A(1-BA).                                          \tag{4}
$$
This phase comparison uses the two directions of this same solution. The method is adapted from the Trisolaris two-sided comparison at an outer maximum, here with the undivided bound (4).

## 4. Transport to P

Keep $C=E_b+V-2/R$ and on either descending leg use
$$
 \dot C=2(1-\Phi)\dot R/R^2+3b\dot b/(8R^2).
$$
Initialize lower bounds $b_-$ on $|b|$ and $C_-$ on C by (4) and $1-2/m+3b_-^2/(16n^2)$. Bootstrap $E_b>.42$, valid initially by the potential bound at the peak. Then $|b|,|u|<1.55$.

Use $R=M-(M-P)s^2$ with 160 equal s subdivisions. On each row i let $l=m-(m-P)((i+1)/160)^2$, $t=n-(n-P)(i/160)^2$ enclose R. Use the same iterated cap A at l. From the peak through this row, (1) and the radial equation give
$$
 -R^2\ddot R\ge k_*=3-9/(16\cdot.42 l)-9 A^2/(8l^2)>0 .
$$
Thus $\dot R^2\ge2k_*(1/R-1/M)$ and the time on this row is at most $d=\sqrt{2nt(n-P)/k_*}/160$. With $\Delta=(n-P)(2i+1)/160^2$ an upper bound on radial width, subtract
$$
 d_b=1.5 A^2 K_f(l,A)d\quad\text{from }b_-,
 \qquad \frac{3A^2\Delta}{4l^4}+\frac{3(1.55)d_b}{8l^2}\quad\text{from }C_- .
$$
The second rule uses $1-\Phi\le 1.5s_{\rm geom}$ with $s_{\rm geom}=a^2/(4R^2)$ and $\dot R\le0$. These lower bounds include the whole current row and every partial prefix. On each row the script checks $b_->0$ and $C_--V_+(l,A)+2/l>.42$, precluding a first failure.

## 5. The first core inequality

At P put $v=-\dot R>0$. Then $\dot I=u-4Pv/3$. Integrating the exact identity for $\ddot I$ to $T=\sqrt{(I(0)-I_*)/(H-2)}>1$, now with time zero at P, gives
$$
 4Pv/3-u+2\int_0^T(1-s/T)(H-U(s))\,ds
 \le 2\sqrt{(H-2)(I(0)-I_*)}.                              \tag{5}
$$
The deficit uses a part of the actual continuation past the shell.

Put $x=b^2$. For a fixed terminal a, (1) and the two lower bounds from Section 4 imply
$$
 u-4Pv/3\le
 \sqrt{4a-4a^2(C_--V_+(P,a)+2/P)-x}
 -\frac{4P}3\sqrt{3(C_--1+2/P)-9x/(16P^2)}.
$$
The right hand side decreases with x on the feasible interval down to $b_-^2$. Indeed its derivative is $-1/(2u_*)+3/(8Pv_*)$, where the stars denote the corresponding radicals. The first is below 1.55 by the last energy test, and the second is bounded below using $x\le1.55^2$. The script verifies $4P v_*/3>1.55$ even at that upper endpoint. The case $u_*=0$ follows by continuity. Thus the same small $b_-^2$ can be used in both terms. Substituting it only in the first term would waste the angular correlation.

For $a\in[p,q]\subset[.39,1.35]$ replace the first radicand after this substitution by its upper bound $4q-4p^2(C_--V_+(P,q)+2/P)-b_-^2$. A negative value excludes the box. Bound the right side of (5) with $a=q$. On the first .15 physical time units $|\dot x|\le2.51$ for the inner vector x and $|\dot y|\le2.17$. Hence the integral term is at least
$$
 .02\sum_{j=1}^{15}(1-t_j)
 \left[H-\frac1{p-2.51t_j}-V_+(P-2.17t_j,q+2.51t_j)\right]_+,
 \quad t_j=.01j .
$$
All denominators are positive by the script. This is a lower sum because the displayed potential majorant increases and the kernel decreases. With terminal strips of width .005 every box strictly violates (5) or is empty. The minimum positive gap on the remaining 21,225 boxes exceeds .03044. No choice of a second orbit after the shell is permissible or needed.

## 6. Conversion and reproduction

At each time choose a shortest pair. We have $R<3.40$ by Sections 2–5. For $R<3$ use $a\le1.83$, and for $3\le R<3.40$ use $a<1.35$. The two closed upper corners give $I<(2.94)^2$ with a uniform strict margin.

Run `python3 -IB narrow22.py`. The checker uses only integer fractions and directed integer roots, with $22/7$ as an upper bound for pi. It checks bounds on full intervals. No empirical orbit or source data enter.
