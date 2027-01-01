# Entry restriction for the angular barrier

This supplement to Barrier.md uses $\sup R\le B$ on the whole orbit and $U\le H=4.002$. All symbols in §§1–4 of that note retain their meaning. In particular x denotes the cosine of the azimuth, t the coordinate $y/(1+\rho)$, and $d\gamma=-dx/(1-x^2)$. The code in strong.cpp and speed.inc adds an estimate for the end with free slope. A contradiction is claimed only when the final sum test passes.

## 1. Instantaneous speed at a syzygy

At the starting syzygy of the backward comparison consider $-.17\le t\le-.03$ (the endpoints are rounded to the dyadics in the code). Set
$$
 \sigma=\operatorname{atanh} y,\qquad
 p=-\sigma_\theta,\qquad P(t)=1.3+5t .
$$
We claim $|p|<P(t)$ there. The adjacent shorter pair has distance $a=sR$, where
$$
 s=\frac{(1+\sqrt3)(t+2-\sqrt3)}{2\sqrt{1+t^2}},
 \quad d=\sqrt{3/2-3s^2/4},\quad
 r=Rd,\quad f=1/s+1/(d+s/2)+1/(d-s/2).
$$
Here r is the distance from the midpoint of the short pair to the third mass. The expression for s follows by squaring and comparing with $1+y/2-\sqrt3\rho/2$. It increases on this interval.

At any syzygy $\dot R$ is the radial component of the velocity. The remaining collinear component $\beta$ and the transverse component $\mu$ satisfy
$\beta^2+\mu^2=2(f/R-1)-\dot R^2$ and $|p|=|\beta|/|\mu|$. Indeed in mass-normalized Jacobi coordinates with the pair of the turn, the tangential collinear speed is $R|\dot\phi|$, the transverse speed is $R\sin\phi\cos\phi|\dot\theta|$, and $y=\cos(2\phi)$. The collinear basis vector and the transverse basis vector are each determined up to sign by the centre, scale and angular-momentum conditions. Changing the selected pair at the same event does not change their speed magnitudes.

Write X for the physical short pair vector and $b=X\wedge\dot X$. Its gap gradient in the mass metric has norm $\sqrt2$, and radial projection s. Hence $|\dot a|\ge\sqrt{2-s^2}|\beta|-s|\dot R|$, $b^2=a^2(2-s^2)\mu^2$. If $|p|\ge P$ we obtain
$$
 |\dot a|\ge d_0=
 \sqrt{(2-s^2)(K_2-V_2)P^2/(1+P^2)}-s\sqrt{V_2},
\qquad |b|\le b_0=a\sqrt{(2-s^2)K_2/(1+P^2)},
$$
where $V_2=2(B-R)(R+B-3)/R^2$, $K_2=2(f/R-1)$. The first radicand may be clamped below by zero. The radial bound is from §1 of Barrier.md.

For all times the lower bound on the short-pair length, even after it ceases to be shortest, is
$$
 a\ge h=(H-2/(\sqrt{3/2}\,B))^{-1}
$$
by $r^2+a^2/4\le 3B^2/2$ and convexity of the outer potential. Orient time so $\dot a\le-d_0$. Initial values only in the following formulas carry a subscript in. Use $r'_{\rm in}\ge-v_r$ with
$$
 v_r=\max(0,3(R\sqrt{V_2}-a_{\rm in}d_0/2)/(2r_{\rm in}))
$$
by $I=a^2/2+2r^2/3$.

Choose $0<c<d_0$ and $l>a_{\rm in}/2$. On the interval up to the first failure of $\dot a<-c$ or $r>l$ use
$$
 T=(a_{\rm in}-h)/c,\quad B_r=3(l^2+a_{\rm in}^2/4)/(l^2-a_{\rm in}^2/4)^2,\quad
 C=l/(l^2-a_{\rm in}^2/4)^2 .
$$
For the field $F(z)=-z/|z|^3$, the radial and tangential eigenvalues of its differential are $2/|z|^3,-1/|z|^3$. Its norm is at most $2/|z|^3$ and any off-diagonal entry in an orthonormal basis has modulus at most $3/(2|z|^3)$. Integrate on the segment from $Y-X/2$ to $Y+X/2$, with $|Y|=r$. Pairing opposite parameters and using convexity in their scalar product gives
$$
 \int_{-1/2}^{1/2}|Y+tX|^{-3}\,dt\le \int_{-1/2}^{1/2}(r+ta)^{-3}\,dt
 =r/(r^2-a^2/4)^2\le C .
$$
The sum of the two outer force magnitudes is also maximal with parallel vectors. The midpoint equation has factor $3/2$ on this sum. Thus $\ddot r\ge-B_r$, $|\dot b|\le1.5a^2 C$, $\ddot a\le b^2/a^3-2/a^2+2Ca$. Thus $r>l$ persists to T if $r_{\rm in}-v_rT-B_rT^2/2>l$, and $|b|\le b_1=b_0+C(a_{\rm in}^3-h^3)/(2c)$. The decreasing-radius comparison now gives
$$
 \dot a^2\ge d_0^2-b_1^2(a^{-2}-a_{\rm in}^{-2})
  +4(a^{-1}-a_{\rm in}^{-1})-2C(a_{\rm in}^2-a^2).
$$
When $4Ca_{\rm in}^3<1$ the derivative numerator $2b_1^2-4a+4Ca^4$ decreases. Thus it suffices to check the lower bound is above $c^2$ at h, since this is already true at the starting end. This excludes the first failure and forces violation of the length floor. The static check bisects only the two numbers $(t,R)$ at the collinear event. It uses no time integration.


## 2. Carrying the initial slope to the first positive angle

The equations of §2 of Barrier.md in $\sigma,p$ read
$$
 \sigma_\theta=-p,\qquad
 p_\theta=(1+p^2)\left(y-\frac{f_\sigma+p f_\theta}{A}\right).
$$
For example $\ell=\rho^2\theta'$, the angular velocity is $\ell/\rho^2$ in the shape clock and $p=-y'/\ell$. Differentiate this identity using $\ell'=4R f_\theta$ and $E_s=4RA$. Equivalently differentiate $g=zx+p\sin\theta/\rho$. The required derivatives at fixed other variable are
$$
 f_\sigma=\tfrac12[\rho^2 w_0-(\rho^2/2+y d)w_--(\rho^2/2-y d)w_+],
\qquad f_\theta=-\tfrac{\sqrt3}4\rho \sin\theta(w_--w_+),\quad d=\sqrt3\rho x/2.
$$

Put $x_0=\cos\theta_0$ as in the checker and $s_0=\sin\theta_0$. On $t_c\le t\le t_b$, $t_c\simeq-.17,\ t_b\simeq-.03$, the initial test implies the barrier
$$
 p>-P(t)+2.9\sin\theta,\qquad 0\le\theta\le\theta_0.
$$
Indeed at contact the right side is negative, $f_\sigma+p f_\theta<0$, and the derivative of $p+P(t)-2.9\sin\theta$ in $\theta$ is bounded below by
$$
 (1+p^2)\left(y-\frac{f_\sigma+p f_\theta}{2 f(1-1/H)}\right)
 -\frac52 p(1-t^2)-2.9x>0.
$$
The code checks these inequalities in 1400 strips. Initial conditions with $t>t_b$ can only enter through $t=t_b$ when $t_\theta\le0$, i.e. $p\ge0$. The left end is inaccessible as in Barrier §3.

Thus $g$ on this strip is strictly above
$$
 g_b(t)=z(t)-[P(t)-2.9s_0]s_0/\rho(t) .
$$
Here $zx\ge z$ and $-P(t)s+2.9s^2$ decreases on $[0,s_0]$. For $t\ge t_b$ use the stationary lower polygon from §3, now starting below $g_b(t_b)$ at the join. A crossing into this second range therefore preserves the bound. Linear interpolation of $g_b$ with vertical allowance $3/N_s^2$ is conservative for $-.171\le t\le-.029$, since the absolute second derivative is below 10. For instance $|z''|<3$, $|(1/\rho)'|<1$, $|(1/\rho)''|<6$ and $s_0<.03$ at the specified scale. The positive initial forward graph allowance is increased to $80/N_s^2$ above .49, using $|z''|<500$ through .831.

## 3. Arithmetic difference in remeshing

In strong.cpp when deleting a knot the same downward shift is applied at both neighbouring endpoints. The shift is the nonnegative part of the chord excess plus a rounding allowance inside the positive part. Since the helper curve rounds down by at most one unit, three units are more than sufficient. Thus the chord stays below the old polygon. No other change to the moving-edge argument is needed.


## 4. Certified bound and scope

**Theorem.** For three planar unit masses with the stated normalization, no complete collision-free trajectory with
$$
 U\le 4.002,\qquad R=\sqrt I\le 2.237
$$
throughout its history can contain consecutive transverse middle labels $iji$ with $i\ne j$. Thus every such turn in the common layer requires
$$
 \boxed{\sup R>2.237,\qquad\sup I>5.004169.}
$$

The upper potential bound alone, with the assumed inertia bound, suffices here. The proof uses the global radial speed estimate in Barrier §1 with the present B, in particular on the collinear data for §1 above. In the moving comparison use $A_+=2(f-f/H)$ with side floor .013 and right limit at the dyadic rounding of .825. The checker verifies both changes from $f\le4.002\cdot2.237$ and the collinear cut near −.17. No earlier numerical result of the moving comparison is required.

The backward start in §2 uses the dyadic rounding of −.03 as a knot. With $N_s=1800$ this is the grid index $-54$. The comparisons use the actual dyadic cut values. Uniform chord allowances at all initial knots are fixed by the derivative bounds in the text. The stationary part begins at that same knot after the chord allowance. It lies below the entrance value from either side. As $\theta$ increases the forward and backward comparisons both apply until the unique common halfway shape. The exact sum of their lower polygons at all common abscissas is positive, which is incompatible with opposite g values.

Run with assertions enabled in this folder.
~~~sh
c++ -O3 -std=c++17 strong.cpp -o strong
./strong 1800 .65 .00025 2237
~~~
The files required by this test are strong.cpp, strong.inc and speed.inc. The three numerical inputs preceding 2237 select the spatial grid and propose the time grid and initial angle. The last parameter gives B in thousandths. Each accepted inequality uses the actual selected dyadics.

The run in result52.txt passed with 4645 nodes in the static speed test (depth 16), 12448 steps on each side and 3327, 3320 final knots. The minimum checked lower bound is $15708266641/2^{41}>.00714$. The coarser run with 1400 and .7 in result5.txt had a negative lower bound at $t\simeq.387$ and gives no conclusion.

The calculation is an outer comparison of two families of inequalities. It neither proves that a motion outside this radius makes a turn nor fixes the optimal cost. At a global maximum on the invariant orbit closure one has $\dot I=0$ and $U\le2$. Thus the remaining complete case can be tested at an actual peak of radius strictly above 2.237 on the closure, without any requirement that the peak itself be in the marked flight. The transfer of a turn to a limiting peak is not claimed.
