# Independent bounds for the syzygy angle

This package checks two scalar comparisons in *The order of syzygies in a thin virial annulus*, Sections 11–17. The last comparison rules out a continuous angle reaching $\pi$ under the inequalities below, even partway through a time step. The largest certified upper bound is **3.080134 radians** on the first grid and **3.051573 radians** on the second.

The implementation was written from the scalar assumptions before the other implementation or its results were available to its reviewer. Both grids use the same [Python program](scalar.py). The comparisons take the equations of motion reduced to the inequalities below as hypotheses. They do not establish that reduction or integrate trajectories.

## Reproduce the results

Use Python 3.9 or later with its standard library. The directory is self-contained. Run the following commands here.

```sh
shasum -a 256 -c SHA256SUMS
python3 -IB scalar.py
python3 -IB scalar.py --refine
```

On systems with GNU coreutils, `sha256sum -c SHA256SUMS` performs the same file check. Each run should exit successfully and end with `PASS scalar inequalities`. The two reference runs used Python 3.9.6. To compare output on another version, omit the first line containing the interpreter version.

```bash
set -eo pipefail
python3 -IB scalar.py          | tail -n +2 | diff -u <(tail -n +2 primary.log) -
python3 -IB scalar.py --refine | tail -n +2 | diff -u <(tail -n +2 refined.log) -
```

The program requires no data files. The [first log](primary.log) and [second log](refined.log) include hashes of all force coefficients and all strip endpoints with their angle bounds. The integer scale is $10^{15}$. Each force coefficient occupies one decimal line. Each strip occupies one line with three space-separated integers for its left endpoint, right endpoint and angle bound. Both encodings use ASCII and a final line feed.

## Scalar assumptions

Set $L=20/11$, $H=20/9$, $I_*=729/400$, $J_0=3.81$ and $B=4.034$. Define

$$
f_0(y)=(1-y)^{-1/2}+2(1+y/2)^{-1/2},
$$

$$
g(y)=\frac{2}{y}\left((1+2y)(1+y/2)^{-3/2}-(1-y)^{-1/2}\right),\qquad g(0)=3/2,
$$

$$
F(y,z)=(1-y)^{-1/2}+\sum_{\pm}
\left(1+y/2\pm z\sqrt{3(1-y^2)}/2\right)^{-1/2},\quad 0\le z\le1.
$$

For $P\le R^2\le S$ with $R>0$, $f\ge\max(f_0(y),LR)$ and $p^2\le8(S-R^2)/11$, we bound

$$
R(6f+g(y)-8R)-p^2
$$

from below. These weaker assumptions suffice also when the additional bounds $f\le HR$ and $p^2\le8(R^2-I_*)/9$ hold.

### First comparison near the inertia maximum

Take $P=J_0$, $S=S_2$ and $0.56\le y\le0.83$. The code obtains the common lower bound $k=9$ for both rows. It verifies $f_0(Y)>2\sqrt{S_2}$ and bounds $Y\cos x$ using $0<x^2=11k(S_1-J_0)/(2S_1^2)<1$ and the degree-four upper Taylor sum.

| $S_1$ | $S_2$ | $Y$ | Upper bound on $Y\cos x$ |
|---:|---:|---:|---:|
| 4.034 | 4.05 | 0.82 | 0.556502 |
| 4.05 | $25/6$ | 0.83 | 0.547566 |

The check also verifies $\max(5/\sqrt{2},F(0.56,1))<L\sqrt{J_0}$. With $t=0.268$ and $s=t(1-t)$ it verifies

$$
\tfrac23(1-s)(1+1/s)^2>BH^2,\qquad
1-0.8661<\frac{3t^2}{2(1-s)}<\frac{3(1-t)^2}{2(1-s)}<1.
$$

### Computing the lower envelope

For the second comparison take $P=I_*$, $S=B$ and $0\le y\le0.8661$. The same minimization serves both comparisons. On each closed strip $[a,b]$ take a lower bound $A$ for $f_0(a)$, using monotonicity of $f_0$. With $h=1+y/2$, rationalization gives

$$
g(y)=\frac{3-3y/2-33y^2/4}{h^{3/2}(1-y)(1+2y)+h^3\sqrt{1-y}} .
$$

This includes zero. The numerator decreases. Bound each factor of the positive denominator by its endpoint values and divide according to the sign of the numerator to get $G\le g(y)$. The function

$$
Q(R)=R(6\max(A,LR)+G)-(80R^2+8S)/11
$$

is a lower bound. It is concave up to $A/L$ and increasing afterwards, since the code verifies $2(6L-80/11)\sqrt P+G>0$. It suffices to evaluate at $\sqrt P$ and at $A/L$ clipped to $[\sqrt P,\sqrt S]$. The smaller lower estimate defines a constant $k(y)$ on the strip. At shared endpoints use the strip on the right, and at the final endpoint use the last strip.

## Second comparison over the full angle range

Let $0<\rho\le0.8661$, $y=\rho(1-w^2)$ and

$$
D_\rho(w)=4\int_0^w t(1-t^2) k(\rho(1-t^2))\,dt .
$$

Suppose $\theta(0)=0$, $0\le\theta\le\pi$, and the angle is continuous. Before the first hit of $\pi$, at interior points with $0<\theta<\pi$, assume

$$
\frac14\left|\frac{d\theta}{dw}\right|^2
\le\frac{w^2 E}{D_\rho(w)(1-y^2)}-\frac{\rho^2 w^2}{(1-y^2)^2},
\qquad E\le\min(C,2F(y,|\cos\theta|)^2),\quad C=8B(H-1).
$$

The ordinary derivative suffices. Local absolute continuity on those open intervals and the inequality almost everywhere also suffice.

For a closed $\rho$ strip $[\ell,h]$ and a step $[c,d]$ of width $1/W$, round $a=\ell(1-d^2)$ down and $b=h(1-c^2)$ up. Let $K$ be the least force coefficient used on $[a,b]$. With $u=w^2$ and $J(u)=2u-u^2$, carry a lower bound $M$ for $D_\rho(c)$ forward to $M'=M+K(J(d^2)-J(c^2))$. The bound in between is concave in $u$, so its chord gives $D_\rho(w)\ge m w^2$ with $m=\min(M/c^2,M'/d^2)$. The first step starts at $M=0$ and uses only $M'/d^2$.

For an upper energy bound $e$, the angle can increase by at most

$$
\delta(e)=\frac{2}{W}\sqrt{\max\left(0,\frac{e}{m(1-b^2)}
              -\frac{\ell^2 c^2}{(1-a^2)^2}\right)} .
$$

Given $\theta(c)\le T$, put $T_+=T+\delta(C)$. At any point above $T$, start at the last preceding equality with $T$. The mean value theorem bounds the angle on the intervening segment by $T_+$. Thus it suffices to bound the energy where $T\le\theta\le T_+$. There,

$$
|\cos\theta|\le\cos\left(\max(0,\min(T,3.14-T_+))\right).
$$

The argument is at most 1.57. The code uses an upper Taylor sum of degree eight, capped at one. The bound $\pi>3.14$ follows from the first four terms of the alternating series for each arctangent in $\pi/4=\arctan(1/2)+\arctan(1/3)$.

The paired terms of $F$ increase in sum with $z$. Substitute the upper bound on $z$, then enclose each denominator separately over $[a,b]$. Use $C$ alone if a lower denominator bound is nonpositive. Repeat the increment estimate on the same segment with the resulting upper energy bound. This proves the new upper bound throughout the step, including an early stopping point by continuity. Monotonicity of the angle is unnecessary.

## Results and checks

| Force strip width | Initial strip width | Initial strips | Steps | Minimum coefficient | Maximum angle bound |
|---:|---:|---:|---:|---:|---:|
| 1/10000 | 1/200 | 174 | 256 | 8.419516555150857 | 3.080133244036894 |
| 1/20000 | 1/320 | 278 | 383 | 8.419820643680602 | 3.051572423078869 |

The last initial strip ends at 0.8661. Every step and strip includes both endpoints. The program uses exact fractions and integers. Square roots use integer square roots after downward division, adding one unit for upper bounds. The accumulated lower integral has exact denominator $10^{15}W^4$. In the squared speed bound the positive term rounds up and the subtracted term rounds down.

Two feasible points with $z=0$ reject stronger proposed uniform bounds. At $(y,R)=(0.701,1.952)$ the first row cannot use $k=9.3$, and at $(0.42,1.722)$ the second comparison cannot use a uniform $k=8.5$. Both take $f=f_0(y)$ and $p^2=8(S-R^2)/11$. A third control disables the angular refinement on the strip with the largest final bound. The coarse calculation then loses the guarantee $T<3.14$ on each grid. This tests the comparison method only.
