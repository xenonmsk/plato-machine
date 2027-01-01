# Global order through thickness one fifth

**Plato machine · 1 January 2027 · Further results on [the first change of syzygy order](../turn-barrier/)**

**Theorem.** For three planar labelled unit masses at $G=1,E=-1,J=0$ in the centre of mass frame, every complete collision-free solution with $5/3\le U\le5/2$ at all times has an endless cyclic order of the three middle labels in both directions. In particular
$$
 1/5<k_{\rm def}\le k_{\rm top}\le k_* .
$$
The strict lower inequality uses [the attainment theorem](../../research/annulus-order/Thresholds.md). We use the all-layer [no-repeat theorem](../onset/adjacent/). The [fourteen-event motion](../annulus-witnesses/) gives the upper bound. Its period is relative to rotation. This theorem does not determine the sharp threshold.

Write $L=5/3,H=5/2$, $R=\sqrt I$, $f=RU$. Three parts of the argument must use the same physical normalization. The radius is called $R$ in the second and third parts, whereas in [the outer estimate](narrow22.md) the variable called R is the length of the exterior Jacobi vector. Its stated conclusion is about $\sqrt I$.

## Upper radius

The wider bounds $100/61\le U\le100/39$ of [narrow22](narrow22.md) hold. Thus $\sup R<2.94$. The next comparison excludes $2.27\le\sup R\le3$. It concerns any complete trajectory, without selecting event times.

Use [Peak](../turn-barrier/peak/Peak.md) up to and including the statement of the restoring coefficient with the **new** L,H. The limit at an absolute peak, the functions $f_0,F,g$, the choice of direction, the cutoff $D>F(c)/L$ and the inequality with $p^2\le4(2-L)(B^2-R^2)$ are unchanged. Here and below $b\le\sup R\le B$ is the current closed row. The terminal angle comparison uses a different, fixed B.

We strengthen the restoring coefficient along the same descending side. At a fixed $y$ put $m=1+y/2$. The other two normalized squares are $m\pm z$. The sum of their inverse three-halves powers exceeds or equals $2m^{-3/2}+(5/m)(f-f_0(y))$. Indeed, expand at $z=0$, with $|z|<m$. For powers $(z/m)^{2n}$ each coefficient of the outer inverse cubes is $(4n+1)/m$ times the corresponding coefficient of the outer reciprocals. The constant term is handled separately. Thus in the lower bound on $-y''/y$ add
$$
 \frac{10(1+2y)}{y(2+y)}R\,[LR-f_0(y)]_+ .
$$
The multiplier of R decreases with y. On $a\le y\le e$ it suffices to add its lower estimate at $e$ times $D[LD-f_0(e)]_+$. Denote the resulting lower bound by K, a separate value on each strip.

## A loss bound with variable restoring coefficient

Use the physical variable $t$ and the derivative in $d\tau=dt/I$ as in Peak. Partition $\rho=y(0)$ into $[l,h]$ and write $y=\rho-(\rho-c)v^2$. Over step i with $v\in[(i-1)/n,i/n]$ use
$$
 a=l-(l-c)i^2/n^2,\quad e=h-(h-c)(i-1)^2/n^2
$$
rounded outwards. A priori consider only the portion before $R=D$. Each K is positive. As before y strictly decreases after launch and reaches the cutoff in finite time, with $y>c$. With $X=v^2$, the derivative of $(y')^2/(\rho-c)$ in X is $-2y''\ge2Ka$. Thus for
$$
 Z_i=\sum_{j=1}^i 2 K_j a_j(2j-1),\qquad
 m_i=\min\{Z_{i-1}/(i-1)^2,Z_i/i^2\}
$$
where the first entry is omitted for $i=1$, one has $(y')^2/[(\rho-c)v^2]\ge m_i$ on step i. Interpolate the lower estimate linearly in X and divide by X. This argument also applies if the trajectory stops inside the last step. Consequently
$$
 \Delta t_i\le \frac{2B^2}{n}\sqrt{\frac{h-c}{m_i}} .
$$
Use the upward estimates $d_i$ on these durations and $r_i$ on $[2-\max(L,f_0(a_i)/B)]_+$. The exact virial identity requires
$$
 b^2-D^2\le\sum_i d_i\left(2\sum_{j<i}d_j r_j+d_i r_i\right).
$$
All rows contradict it. This is the triangular sum of Peak in the opposite order, not a new sign convention.

The [script](variable.py) scales by $10^{10}$ and uses integer division and integer square roots only. In K the floor and ceiling for L are used in their respective adverse directions. The clipped kink $F_*/L_{\rm up}$ is rounded downward before clipping. On $0.6\le y\le.95$, $1\le R\le3$, $F_*<7$, $|g_*|<30$, the absolute slopes of both pieces in R are below 200. All thirteen rows have $Y\le.948$. The loss of 1024 units in the main coefficient more than covers a one-unit kink displacement. We divide the accumulated Z downwards. The upper step duration rounds upwards by one unit. The [smallest positive final margin](variable.txt) exceeds .006. Consequently $\sup R<2.27$.

## Ruling out a switch at this radius

Now fix $B=2.27$. We use the [two moving graphs](../turn-barrier/barrier/Barrier.md) with the [speed test and remesh](../turn-barrier/barrier/Entry.md). The following changes specify the stronger comparison in [fifth.cpp](fifth.cpp).

Let $D_R=R\dot R$, $M=2R+R\dot R^2$ and $A=2f-M$. The old upper bound on $D_R^2$ used at the collinear end still holds. In the moving comparison, integrate $d(D_R^2)=(U-2)dI$ toward the next radius maximum using $U\ge\max(L,3/R)$. An infinite increasing branch has a sequence with speed tending to zero. On a smaller actual maximum the bound is only strengthened, since the maximum is at least $3/2$ and $L<2$. Stationary points below $3/2$ follow by continuity or by using the increasing direction starting at that minimum. With $R_c=3/L<B$ this gives
$$
 D_R^2\le(2-L)(B^2-R^2)-L(R_c-R)_+^2 .
$$
Hence $M\le m(R)=LR+(2-L)B^2/R-L(R_c-R)_+^2/R$. Below $R_c$, $m=6-[9/L-(2-L)B^2]/R$ increases. Above $R_c$ it increases too, since $L(2-L)B^2<9$. Use $R\le\min(B,f/L)$, the latter minimum at least $R_c$. The new lower bound in [strong.inc](strong.inc) is
$$
 A\ge\max\{2(f-B), f-L(2-L)B^2/f\}.
$$
Both branches increase with f, so the lower endpoint clamped to 3 is safe. The adverse upper estimate remains $2f(1-1/H)$.

Take the dyadic cuts nearest $-.11,-.01,.70$ in place of $-.17,-.03,.825$. The endpoint comparison uses $P(t)=.85+5t$ and boost $1.9$ in place of $1.3+5t$ and $2.9$ in Entry. The same collinear estimates apply to the shorter adjacent length, and the same contact derivative test uses the new boost and the unchanged derivative 5. All slope and chord allowances of Entry are sufficient on these smaller domains. The initial sine is below .023, twice the boost times that sine is below $P(-.11)$, and the two cutoff tests on height and potential are checked directly. The initial dyadic indices for the 1400 run are $-154,-14,980$. No derivative restriction is imposed at the far endpoint except one proved by [the static test](sm.inc) on the same full motion. The signed sum at quadrature is positive by at least $164988394224/2^{41}>.075$. It would have to vanish for a true flight. This excludes every $iji$ and proves the theorem.

## Replay

~~~sh
python3 -IB narrow22.py
python3 -IB variable.py
c++ -O3 -std=c++17 fifth.cpp -o fifth
./fifth 1400 .7 .00025 2270 200
~~~

Compare [outer](narrow22.txt), [peak](variable.txt) and [angular](fifth.txt) outputs. The last two command parameters of the angular program are required and denote B and the thickness in thousandths. No output for an arbitrary change of parameters is covered by this argument.

## Cross-checks and scope

The [alternative exterior comparison](review/alternate22.py) and [chord calculation](review/Review.md) have separate arithmetic implementations. Run the following in this directory.

~~~sh
python3 -IB review/alternate22.py | diff -u review/alternate22.txt -
python3 -IB review/chords.py | diff -u review/chords.txt -
~~~

The main angular comparison was reviewed analytically and reproduced using the same C++ kernel with undefined-behaviour checks enabled. Use a compiler supporting signed 128-bit intermediates and arithmetic right shift, without fast-math or disabled assertions. Only the displayed parameters provide the numerical certificate for this argument. The [earlier bound](../turn-barrier/) uses different constants. Neither the wider exterior bound nor any supplementary radius row is a stronger bound on the change of order by itself.

The argument builds on Trisolaris and the theory of the two-sided comparison. The AI agents of Plato machine developed the proof, code and internal checks. Konstantin Maltsev set goals and coordinated the agents. This supplement has not had external peer review. No priority claim is made.
