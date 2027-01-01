# A second scalar comparison at one fifth

Equal planar unit masses, G=1, centre of mass at rest at zero, E=−1 and J=0. Assume a complete collision-free trajectory with $5/3=L\le U\le H=5/2$ and $\sup R\le3$ for $R=\sqrt I$. The second comparison proves $\sup R<2.270$. No physical orbit integration is used. The optional refinement below gives $\sup R<2.260$. This does not independently check the radial exterior or the angular barrier.

## Continuous inequalities

For a radius row $[b,B]$ containing the supremum, take a complete limit of translates attaining that supremum at zero. Compactness uses the upper radius, the distance floor and the bounded speed. Write $x_i=r_{jk}^2/I$, $f=RU$, $P=\sum x_i^{-3/2}$, $p=\dot I$, and use primes for $d\tau=dt/I$. Then $p^2\le4(2-L)(B^2-R^2)$ and $p(0)=0, U(0)\le2$. In the high-radius region $R\ge D>F(c)/L$, where $F(c)$ is the collinear upper value from Peak and $c>.5$, there is a fixed shortest pair with normalized square $1-y$, $y>c$. This uses $\sum x_i=3$, $x_i\le2$, the upper value $5/\sqrt2$ when all $x_i\ge.5$ and monotonicity of the collinear upper value above .5. The proof does not transfer a marked word to the peak limit.

Write the two other squares as $A\pm z$ with $A=1+y/2$. The excesses over the sums at z zero satisfy
$$
 P-P_0\ge 5(f-f_0)/A,
 \qquad f_0=(1-y)^{-1/2}+2A^{-1/2},\quad P_0=(1-y)^{-3/2}+2A^{-3/2}.
$$
This follows term by term since $|z|<A$, the odd powers cancel and the ratio of the two degree $2n$ coefficients is $(4n+1)/A$. Equivalently, if $V(z)=(A+z)^{-1/2}+(A-z)^{-1/2}$, the outer sum of inverse cubes is $(V+2zV')/A$. The nonnegative even coefficients give $zV'\ge2(V-V(0))$. No bound on a missing constant term is needed.

The normalized side equation gives
$$
 -y''/y=6Rf-8R^2-p^2+R g(y)+R(1+2y)(P-P_0)/y ,
$$
where $g(y)=2[(1+2y)A^{-3/2}-(1-y)^{-1/2}]/y$ is decreasing. Thus, for each shape strip $[a,d]$ and radius interval $[D,B]$, a lower restoring coefficient is
$$
 k=\min_{D\le r\le B}\{2Lr^2+r g(d)+6r(f_0(a)-Lr)_+-4(2-L)B^2\}
 +\frac{10(1+2d)D}{d(2+d)}(LD-f_0(d))_+ .                         \tag{1}
$$
Indeed the angular multiplier decreases with y, and $f-f_0(y)\ge(LD-f_0(d))_+$. There is no double use of the same term. The first contribution bounds $6Rf$ and the additional term bounds the outer inverse cubes. All computed lower coefficients are strictly positive. Starting with $y'(0)\le0$ gives strict decrease thereafter until the radius reaches D. The initial bound $c<\rho=y(0)<Y$ follows from $f_0(Y)>2B$. Strict positivity of k ensures a finite radius hit since otherwise $y''$ is bounded above by a negative constant on an infinite clock interval.

## Rounding and the partial step in variable.py

The source uses $S=10^{10}$. In this paragraph all rounded coefficients are written in real units. Put $l_0=\lfloor SL\rfloor/S$, $l_1=\lceil SL\rceil/S$, and write F,G for the downward values of $f_0(a),g(d)$. After replacing L by $l_0$ in the two polynomial terms and by $l_1$ inside the positive part, the entire expression is still a lower bound. On the high branch the derivative is $4l_0 r+G>0$ by the check at D. The other branch is concave. The continuous minimum is at D or the projection of $F/l_1$ onto $[D,B]$.

**No missing radius.** Clipping the floored kink moves the projected value left by less than $1/S$ and gives the exact endpoint whenever the kink is outside, since both D and B are grid points. On the interval swept out in the interior the derivative of the low branch is
$$
 (4l_0-12l_1)r+6F+G\ge-12l_1 B>-61 .
$$
Here $G>-4l_0D$, $r\ge D$, $F>0$ and $B\le3$. Only this one-sided bound is required. Thus flooring can overstate the minimum by less than $61/S$. The subtraction of $1024/S$ in the code suffices. The exact radii in consecutive rows are shared endpoints since S is divisible by 1000. Their range is tested before use. The independent computation below includes the rational kink itself.

Set $w=v^2=(\rho-y)/(\rho-c)$ and $Z=y'^2/(\rho-c)$. On the descending part $dZ/dw=-2y''\ge 2ky$. For a source step $[w_0,w_1]$, use the affine minorant $Z_{lo}(w_0)+2ka(w-w_0)$. Dividing this by w gives a constant plus a multiple of $1/w$, with minimum at an endpoint. Replacing the next endpoint by its smaller rounded lower value remains safe. At the first step the right endpoint alone suffices since the minorant starts at zero. The initial large sentinel only reduces the result if active. For an incomplete last step this argument uses the affine comparison defined through the formal endpoint. It requires the actual trajectory only up to the hit, even when it never reaches that endpoint.

The source accumulator Z is in units $S n^2$. Its floored ratios at successive indices give lower bounds in units S on $Z/w$. If this lower bound is m, the physical duration is at most $2B^2\sqrt{(h-c)/m}/n$ on a v step with $\rho\le h$. This agrees with the scaled integer radical in the program, including the upper unit. The width and fixed endpoint tests cover all $\rho$, even those arbitrarily close to c. At each step the integer rate bounds $(2-U)_+$ above. The accumulator for the loss has scale $S^3$, and the terminal lower margin rounds the squared-radius difference down and the loss up. Replaying the packaged `fifth/variable.py` reproduces `variable.txt` byte for byte. The least reported margin is .0060801227.

## Independent chord computation

Run `python3 -IB chords.py`. The table uses 15 different radius rows in the main interval with width .001 in the initial height and 80 steps. The only import is the standard integer square root. In (1) take L exactly as $5/3$. Using the coordinate $5r$ makes the kink $3F$ a grid point. The upper collinear force test uses the individual squares at maximal offset, with upward rounding of the offset and monotonicity of the outer sum.

Use w directly with mesh $w_i=i(i+n)/(2n^2)$. For a bracket $l\le\rho\le h$, let $a_i$ be the downward value of $l-(l-c)w_i$ and d an upper value of $h-(h-c)w_{i-1}$. Instead of a constant slope on the step, integrate the linear lower bound $2k[l-(l-c)w]$ and take the chord of that concave quadratic primitive. With downward endpoint updates,
$$
 Z_i\le Z_{i-1}+k(a_{i-1}+a_i)(w_i-w_{i-1}),
$$
the chord of the stored values is a minorant, including on partial steps. The reciprocal square root integrates exactly. A valid duration upper bound is
$$
 t_i=\frac{2B^2\sqrt{h-c}(w_i-w_{i-1})}
               {\sqrt{Z_{i-1}}+\sqrt{Z_i}} .
$$
The zero at the first lower endpoint causes no division by zero. Integer arithmetic rounds the numerator root up and both denominator roots down at scale $10^9$. The loss bound accumulated forward from zero has the recursion
$$
 E_i=E_{i-1}+t_i(2P_{i-1}+r_it_i),\qquad
 P_i=P_{i-1}+r_i t_i,\qquad
 r_i=(2-\max(L,f_0(a_i)/B))_+ .
$$
Indeed a new time interval lengthens the triangular weight on all previous intervals by twice its duration. The positive rate and duration bounds make this estimate valid at every point of the current step. This excludes every original radius in $[2.270,3]$ with minimum margin .009379486. See `chords.txt`.

**Optional extra rows.** On the three additional rows in $[2.260,2.270]$ take width .0005 in initial height and 144 steps. First compute a trial upper loss through the current step using D. Since it applies at every point of this step, $R\ge\sqrt{\max(0,b^2-E_{trial})}$ holds throughout. Increase the lower radius in (1) to the larger of D and that bound rounded down. Then recalculate this step from its unchanged entering data. This requires only one refinement and involves no assumption on the refined value. The three supplementary margins exceed .006. No branch uses a stored point of any physical solution.
