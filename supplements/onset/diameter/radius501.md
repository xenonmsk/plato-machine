# A diameter bound throughout the proposed onset layer

The estimate uses the integrated shortfall of the potential from its upper limit and examines the two time directions from a single radius.

**Theorem.** For three planar unit masses with G=1, centre of mass at rest at zero, E=−1 and J=0, let a collision-free solution exist for all real times and satisfy
$$
 \sup_t |2/U(t)-1|\le 501/1000 .
$$
Then the diameter D is strictly less than 501 at every time. There is no assumption of periodicity, recurrence, syzygies, or a limiting state at infinity. The proof uses the attached finite rational comparison, radius501.py, without orbit samples.

## 1. Access to the test radius

Use
$$
 L=2000/1501,\quad H=2000/499,\quad h=1/H,\quad L\le U\le H.
$$
Write x for a pair vector and y for the vector from its midpoint to the third mass. Set
$$
 a=|x|,\quad R=|y|,\quad V=|y+x/2|^{-1}+|y-x/2|^{-1},\quad
 b=x\wedge\dot x,\quad e_b=|\dot x|^2/4-1/a.
$$
Then
$$
 y\wedge\dot y=-3b/4,\qquad e_b=-1+V-\dot R^2/3-3 b^2/(16R^2).
$$
All pair distances exceed h. We use $|\dot x|<3.5, |\dot y|<3.01$ from $K=|\dot x|^2/4+|\dot y|^2/3=U-1$.

Suppose $D\ge501$. Take a shortest pair there. Then $a\le3/L$, $R\ge501-a/2$ and $V\le2/(501-3/L)<1/6$. Hence $e_b<-5/6$, $a<1.2$ and the initial $R_i>500$. Choose time towards decreasing R, allowing initial zero derivative. Put
$$
 A=1.2,\quad B=A^2/4=.36,\quad J_b=9A/16=.675,\quad R_c=2.2 .
$$
While $e_b\le-5/6$, $R\ge R_c$, one has $a\le A$, $b^2\le4(a-5a^2/6)\le A$, and
$$
 \frac2R-\frac B{R^3}\le V\le\frac{2R}{R^2-B},\qquad
 \ddot R\le-3/R^2+J_b/R^3+4.5B/R^4<0.
$$
For the potential take the symmetric minimum and maximum in the angle cosine. For the acceleration write $z=(x\cdot y)/(2R^2)$ and $s=a^2/(4R^2)$. The exact inward acceleration before the centrifugal term is $3/R^2$ times the average at $\pm z$ of $(1+z)(1+2z+s)^{-3/2}$. Its second derivative has numerator $9+3z-6s>0$ with denominator $(1+2z+s)^{7/2}$ since $\sqrt s<.3$. The average is at least $(1+s)^{-3/2}\ge1-1.5s$.

Integration on descent gives
$$
 \dot R^2/3\ge S(R)=2/R-B/R^3-J_b/(3R^2)-2/500 .
$$
Indeed the initial positive inverse powers of orders two and three can be dropped. Thus
$$
 -e_b\ge1+S(R)-2R/(R^2-B)>5/6.
$$
The minimum occurs at $R_c$ by writing $2R/(R^2-B)-2/R=2B/[R(R^2-B)]$. This closes the bootstrap. Strict negative acceleration bounded away from zero on $[R_c,R_i]$ yields a finite descent.

Reverse time and put the crossing $R=R_c$ at time zero. We now have $v=\dot R(0)>v_0=1.573$ by $3S(R_c)>v_0^2$. The known outward segment lasts longer than $(A-h)/(.5)$ by the bound on $|\dot y|$ and its final radius above 500. On that segment $a\le A$, $R\ge R_c$. At time zero
$$
 .31\le a_0\le1.2,\qquad u=-a_0\dot a(0)\in[-1.2,1.2].
$$
Use $1/.31+2/R_c-B/R_c^3>H$ and $u^2+b(0)^2=4(a_0+a_0^2 e_b(0))\le A<A^2$.

## 2. A strengthened virial inequality

Set $I=a^2/2+2R^2/3$, $I_*=9/H^2$. Jensen gives $I\ge I_*$ and $I''=2(U-2)$. At the section $I'(0)=4R_c v/3-u$. Integrating the exact identity backwards to time $-T$, where $T=\sqrt{(I(0)-I_*)/(H-2)}>1$, gives
$$
 \frac43R_c v-u+\mathcal D\le M(a_0),\quad
 M(a_0)=2\sqrt{(H-2)(I(0)-I_*)},\qquad
 \mathcal D=2\int_0^1(1-s)(H-U(-s))\,ds.                 \tag{1}
$$
Indeed the exact deficit before dropping the tail uses $2(1-s/T)$ on $[0,T]$. Both the kernel comparison and the truncation use $H-U\ge0$.

For a box $a_0\in[p,q], u\in[u_-,u_+]$ put $M_+=M(q)$ and $v_+=(u_++M_+)/(4R_c/3)$. If $v_+<v_0$ discard the box. Otherwise define
$$
 e_+=\frac{2R_c}{R_c^2-q^2/4}-1-v_0^2/3<0,\qquad
 b_+^2=\frac{4q+4p^2e_+-\max(0,u_-,-u_+)^2}{1+3p^2/(4R_c^2)}.
$$
The energy identity and $b^2=4(a+a^2 e_b)-u^2$ at the section imply $b(0)^2\le b_+^2$. A negative upper bound discards the box. The binary energy is enclosed by
$$
 e_-=2/\sqrt{R_c^2+q^2/4}-1-v_+^2/3-3b_+^2/(16R_c^2)
 \le e_b(0)\le e_+.
$$

## 3. Force bounds used on both sides

Let $\ddot x=-2x/a^3+F$, where $F=f(y-x/2)-f(y+x/2)$ and $f(z)=z/|z|^3$. For $R>a/2$ define $C=R/(R^2-a^2/4)^2$. The difference F is the integral of $-Df(y+tx)x$ for $-1/2\le t\le1/2$. This matrix has eigenvalues $2,-1$ divided by $|y+tx|^3$. For each pair $\pm t$ the sum of the two weights is maximized at collinearity by convexity. The collinear integral is exactly C. The off-diagonal entry in an orthonormal basis is at most half the spectral gap in magnitude. Consequently
$$
 |F|\le2a C,\quad -a^2 C\le x\cdot F\le 2a^2 C,\quad
 |\dot b|\le1.5 a^2 C,\quad |\dot e_b|\le3.5a C.          \tag{2}
$$
Also $\ddot R\ge-3(R^2+a^2/4)/(R^2-a^2/4)^2$ by the sum of magnitudes of the outer attractions, maximized at collinearity. All these positive bounds use decreasing functions of R and increasing functions of a.

## 4. Outward exclusion by binary contraction

Set $c=.5$. On the known outward segment $1.5 C<.165$ and $2 C<.22$. If $u_->cq$, initial $\dot a<-c$. Until a first failure of this speed bound, (2) gives
$$
 |b|\le b_*:=b_++ .165(q^3-h^3)/(3c),\qquad
 \ddot a\le b_*^2/a^3-2/a^2+.22a .
$$
Multiply by $2\dot a<0$ to get
$$
 \dot a^2\ge \dot a(0)^2-b_*^2(a^{-2}-a_0^{-2})
          +4(a^{-1}-a_0^{-1})-.22(a_0^2-a^2).
$$
The right hand side has no interior minimum. Its derivative in $a$, multiplied by $a^3>0$, equals $2b_*^2-4a+.44a^4$. This is strictly decreasing since $1.76 A^3<4$, so any interior critical point is a maximum. Concavity in the reciprocal variable is not needed and would not hold in general. It starts strictly above $c^2$. If
$$
 (u_-/q)^2-b_*^2(h^{-2}-q^{-2})+4(h^{-1}-p^{-1})-.22(q^2-h^2)>c^2,   \tag{3}
$$
then it is strictly above $c^2$ at the other endpoint as well. This precludes the first failure and forces $a\le h$ within $(A-h)/c$ units. Hence the box is impossible.

## 5. Inward exclusion by virial deficit

For boxes remaining, use time $s=-t$ and $w=a^2$. Start with bounds $W\le w\le Z$ and $d_-\le dw/ds\le d_+$ given by $[p^2,q^2]$ and $[2u_-,2u_+]$. Keep lower bounds $r_0,-v_+$ for $R,dR/ds$ and binary energy bounds $e_-,e_+$. Initially $r_0=R_c$. Use steps of length $\Delta$ with $s+\Delta\le1$. On the entire step use
$$
 r=r_0-3.01\Delta,\quad l=\max(h,\sqrt W-3.5\Delta),\quad
 a_+=\sqrt Z+3.5\Delta.
$$
These are respectively lower bounds on R and a, and an upper bound on a. If $r-a_+/2<.35$ stop and subdivide the initial box. Add the following lower bound to the accumulated deficit:
$$
 2\Delta(1-s-\Delta)
  \max\{0,H-1/l-2r/(r^2-a_+^2/4)\}.
$$
If the accumulated value exceeds $u_++M_+-4R_c v_0/3$, discard by (1).

Otherwise put $C_+=r/(r^2-a_+^2/4)^2$. Enlarge the energy interval at each end by $3.5\Delta a_+ C_+$ using (2). The *enlarged* endpoints now apply on the whole step. Since
$$
 w''=8e_b+4/a+2x\cdot F=2|\dot x|^2-4/a+2x\cdot F,
$$
the following enclose its second derivative throughout the step:
$$
 l_2=\max(-4/l,8e_-+4/a_+)-2a_+^2 C_+,\qquad
 h_2=\min(8e_++4/l,8(H-1)-4/a_+)+4a_+^2 C_+ .
$$
Update the lower and upper bounds for w by adding the corresponding $d_\pm\Delta$ and half the corresponding acceleration bound times $\Delta^2$. Clamp the new lower bound to at least $h^2$. Update the two first derivatives by the corresponding acceleration bound times $\Delta$. With $B_+=3(r^2+a_+^2/4)/(r^2-a_+^2/4)^2$, update
$$
 r_0\gets r_0-v_+\Delta-B_+\Delta^2/2,\qquad
 v_+\gets\min(3.01,v_++B_+\Delta).
$$
These are integral inequalities on entire steps. The test never extrapolates a single sampled trajectory.

## 6. Certificate and consequences

Run `python3 -IB radius501.py`. Start with $[.31,1.2]\times[-1.2,1.2]$. Subdivide both coordinates at their midpoints if a box was not excluded. Use $\Delta=1/100$ at depths below eight and $1/250$ thereafter. All operations use rational arithmetic, with directed rounding to a grid of step $10^{-8}$ where indicated. Square root enclosures use integer square roots. The proof completes at depth eight with 2308 leaves: 26 via the initial virial bound, 10 by energy, 329 by (3), and 1943 by (1) with positive deficit. No empty propagated interval is needed. The checker aborts if the prescribed splitting budget is insufficient.

This excludes the hypothesized distant state. It follows that the full layer is compact in physical phase space: use $D\le501$, the positive distance floor and the speed bound, and then closedness of the all-time test by continuous dependence. Strictness of all comparisons with finite termination also permits a slightly enlarged cap by continuity. In particular neither an escaping end nor loss of compactness along diverging diameters can explain a defect minimizer or a sequence of periodic competitors below the given cap. No periodicity, recurrence or shadowing conclusion follows from this compactness alone.

An [independent implementation](other.py) uses the squared separation and the inward product, integrates the linear deficit weight on each slab and rounds directed bounds at a different scale. Run python3 -IB other.py and compare [its output](other.txt). The initial rectangle is $[0.31^2,1.2^2]$ times $[-1.1,1.1]$ because $u^2\le1.2$. Both closed children are retained at every split. Empty propagated intervals give no exclusion credit in this version. The underlying physical inequalities are common to both calculations.
