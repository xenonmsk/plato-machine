# From a local action expansion to the measured branches

## Equations and space

Use the [fixed-domain equations and action](../period_law/proof.md#1-the-fixed-domain-equations). Here $a,b,c$ are physical masses, $M=a+b$, $f^3=M/(M+c)$, $\beta=1-f^3$, $d=(a-b)/M$, and $A=(1+d)/2$, $B=(1-d)/2$ are the two inner mass fractions. Let $r$ be the signed frequency ratio, $u=|r|$, $\epsilon=fu^{2/3}$ and $q=1/u$. The factor called q in the action formula of the earlier derivation is $AB$ here. The periodic factors x and y have inner and outer mean frequencies 1 and r after removal of the mean rotations, in the sense that the physical vectors in frequency-normalized units are $e^{is}x((1-r)s)$ and $e^{irs}y((1-r)s)/\epsilon$. The factors themselves have zero winding near one.

Use absolutely summable complex Fourier series, with norm the sum of absolute values of the coefficients. Reflection means real coefficients on the physical slice. In the complexification the operation star flips the mode index **without** conjugating any coefficients. It is isometric. The analytic continuations of inverse distance and force around one are
$$
 V(X)=X^{-1/2}(X^*)^{-1/2},\qquad F(X)=X^{-1/2}(X^*)^{-3/2}.
$$
Use the binomial expansions about one. Homogeneous terms of degree j have operator norm at most 1 for V and $j+1$ for F by the convolution inequality. At distance Z from one the first three differential bounds for F are $2/(1-Z)^3,6/(1-Z)^4,24/(1-Z)^5$. The derivatives are bounded on all directions by differentiating the positive majorants.

Write $D=-i\partial_\theta$, $L=1-r$, $X=x-1$, $y=1+m+w$ with w of zero mean. Let $Y_+=y+B\epsilon e^{i\theta}x$, $Y_-=y-A\epsilon e^{i\theta}x$,
$$
 W=A F(Y_+)+B F(Y_-),\qquad
 G=\frac{\beta\epsilon^2}{f^3}e^{-i\theta}(F(Y_-)-F(Y_+)).
$$
Use $K=(1+LD)^2-DF(1)$ and the iteration
$$
 X\mapsto K^{-1}(F(1+X)-1-DF(1)X-G),\quad
 m\mapsto m+(\langle W\rangle-1-m)/3,\quad
 w\mapsto r^2(r+LD)^{-2}\Pi W ,
$$
where the brackets denote the constant coefficient and $\Pi$ removes it. These fixed point equations follow by substitution. The inverses gain two derivatives on high modes. Each fixed point is a classical solution, and repeated substitution gives smoothness.

K has value 3 on constants. On Fourier coefficients with indices $j,-j$, $j\ge1$, the diagonal entries are $(1\pm jL)^2+1/2$, the off-diagonal is $3/2$, and the determinant is $(jL)^2((jL)^2-1)$. For $0<|r|\le U$ the inverse norm is at most $K_o/|r|$ on odd modes, $K_e$ on even modes, where
$$
 K_o=\frac{(2+U)^2+2}{(1-U)^2(2-U)},\qquad
 K_e=\frac{(3-2U)^2+2}{(2-2U)^2((2-2U)^2-1)} .
$$
For j = 1 use $|L^2-1|\ge |r|(2-U)$. For higher indices use that $((1+s)^2+2)/(s^2(s^2-1))$ decreases for $s>1$, evaluated at $s=j|L|$. The inverse on outer oscillations has norm at most $(1-2U)^{-2}$. These estimates remain valid for complex r.

## Real solutions

The [real bounds](bounds.py) split X into odd and even modes. The reference membership test uses
$$
 \|X_o\|<0.15u,\quad\|X_e\|<1.5u^2,\quad
 |m|<0.45\epsilon^2,\quad\|w\|<0.05\epsilon^2 .
$$
At $u\le0.018$, $\epsilon\le0.07$ and arbitrary positive masses, the last four rows computed by **check** are below one in this set, using difference weights $(u,2u^2,0.075\epsilon^2,0.075\epsilon^2)$. This proves **at most** one solution in the set. Existence will come separately. For the auxiliary real boxes in [the checker](connect.py), all eight rows are below one, giving both invariance and uniqueness. These larger boxes all contain the reference set at their own parameters.

Here are the inequalities implemented by the checker. Put $Z=O u+E u^2$ for the sum of the two inner radii, Y for the sum of the two outer radii, $H=1+Z$ and $R=(1-Y-\epsilon H)^{-1}$. The central nonlinear quadratic term has odd bound $6OE u^3$, even bound $3(O^2u^2+E^2u^4)$. These follow by parity in the bilinear product, also for factors with indices reversed. All higher terms sum to at most $4Z^3/(1-Z)^2$. In a direction with component norms $v_o,v_e$, total v, the quadratic bounds become $6(Eu^2 v_o+Ou v_e)$ and $6(Ou v_o+Eu^2 v_e)$, and the remaining derivative is bounded by $12 Z^2 v/(1-Z)^4$.

At $x=y=1$, expand G in powers of the offsets. The term of degree j in the force expansion contributes at most $(j+1)\beta u^2\epsilon^{j-1}|A^j-(-B)^j|$ with parity $j-1$. The first two weights are 1 and $|d|$. Bound the rest after division by $\beta u^2$ by $4\epsilon^2/(1-\epsilon)^2$. In directions of inner and outer sizes v and b the variation of G is at most $\beta u^2(2R^3v+6R^4Hb)$ by the mean value formula along the segment joining the arguments. Use the radii themselves here to enclose the change from the centre.

For W the first-order offsets cancel. The difference from $F(y)$ is bounded by $3AB R^4\epsilon^2H^2$. Its derivative is bounded by $AB\epsilon^2(6HR^4v+12H^2R^5b)$. Use $AB\le1/4$. For $F(y)$ use the previous central bounds without the parity split, retaining $DF(1)w$ on the oscillations. The linear constant cancels from the mean iteration. Divide each row by its own radius or difference weight. After division every majorant is nondecreasing in the independent caps for u and ε. In particular the odd quadratic derivative is divided by $u^2$ and the outer mean derivative by $\epsilon^2$. This explains why the tests extend all the way to arbitrarily small nonzero u.

Along a ray of fixed masses the [analytic germ](../period_law/proof.md#2-lifting-the-eccentricity-mode) lies in the broad real box for small u. Its odd component is $O(u^{5/3})$, its even displacement is $O(u^2)$, and its leading even coefficient is the constant plus the second harmonic forced by the quadrupole. The leading even norm divided by $u^2$ is at most $2\beta K_e$, strictly below the corresponding E by the invariant row. For the outer mean use $m=(AB/4)\epsilon^2+o(\epsilon^2)$ and $w=O(u^2\epsilon^2)$. Hölder estimates with two derivatives imply absolute Fourier convergence. The contraction consequently selects that same germ and continues it. Every individually accepted flight in such a box is identified by [Fourier membership](../anchor/README.md).

## Analytic comparison

Write $r=t^3$, $\epsilon=ft^2$, $d=tz/f$, $z_0=\sqrt{1552/225}$. Use each profile $(l,h,T,\delta)$ in [the numerical report](sample/report.json), divided by 1000. In this section h denotes a bound on f. The complex domains are
$$
 0<|t|\le T,\qquad |f-(l+h)/2|\le(h-l)/2,\qquad |z-z_0|\le\delta .
$$
The proof also works with $|z|\le2.627+\delta$. Throughout,
$$
 1-h^3\le|\beta|\le1-2((l+h)/2)^3+h^3,\quad
 |d|\le D=T(2.627+\delta)/l<1 .
$$
The upper bound follows by expanding the cube around the centre. Replacing f by a real interval without bounding the complex variation would not justify the derivative estimates below.

### Polynomial residual

[Formal arithmetic](formal.py) works over rational Laurent polynomials in f and polynomials in z, t and the Fourier characters. The iteration is just a way to obtain a candidate. Direct substitution checks that the three residuals
$$
 E_x=(1+LD)^2x-F(x)+G,\quad
 E_m=\langle W\rangle-1-m,\quad
 E_w=(r+LD)^2 w-r^2\Pi W
$$
vanish through degree 22 in t. In these expressions D denotes the Fourier multiplier specified at the start, distinct from the contrast cap. No Fourier modes at the retained degrees are discarded. The actual solution is not assumed to equal the polynomial. The predictor displacements start in degrees at least 6 and 4 for x and y respectively.

Multiply the [action](../period_law/proof.md#1-the-fixed-domain-equations) by $4AB=1-d^2$ and call it J. This J denotes an action, not angular momentum. The identity for its value on the predictor is checked through degree 33. For the outer kinetic term compute through degree 37 before division by $t^4$. Its factor is $2\beta/(f^2t^4)$, and the outer potential factor is $4\beta t^2/f^2$. The first two possible odd terms of the difference obey the exact polynomial identity
$$
 \frac{J_{\rm pred}(-t)-J_{\rm pred}(t)}{\beta^2 t^{15}}
 =(1-d^2)(97/16-225z^2/256)+O(t^4).
$$
The equality through degree 17 before division is a symbolic comparison, including the vanishing of all lower odd terms. At negative t the contrast changes sign too. The change $d\mapsto-d$ at fixed r is absorbed by shifting both periodic factors by π in θ and exchanging the inner labels. This leaves the action invariant. Equivalently each formal coefficient obeys the corresponding parity, and the contracted solution is unique. The two senses at the same physical masses are therefore compared by this difference.

### Bounding the omitted terms

[Positive coefficient arithmetic](majorants.py) retains absolute masses through degree 37 and one bin for all higher degrees, evaluated at T. Products add degrees with saturation at the last bin. For a series V with zero constant coefficient and total mass below one, the reciprocal majorant $(1-V)^{-1}$ uses exact convolution through degree 37. Its final bin is the total geometric sum minus these terms. The input bound for each coefficient of $t^k e^{ij\theta} z^b$ first factors the lowest power of f and then uses a binomial expansion about $(l+h)/2$ before summing absolute values. This keeps cancellations within a coefficient.

For an argument $1+v$ use the first or second power of its reciprocal majorant for potential or force. For the outer arguments bound the displacement by the sum of the y displacement and $\epsilon(1+D)(1+\|X\|)/2$ with degrees retained. Derivatives in θ cost the absolute mode number. The resulting tails of the three residuals start at degree 23. All computed tail bounds for J beyond degree 33 account for the lost four powers in the outer kinetic term. No unknown series coefficients are assigned numerical values.

### Contracting around the polynomial

The [local calculation](rouche.py) takes error radii $b_o,b_o/16,b_m,b_w$ in the odd inner, even inner, mean outer and oscillating outer components. With $s=|t|/T$ multiply the inner radii by $s^{17}$ and both outer ones by $s^{20}$. It suffices to check the inequalities at the caps. In the inner equation the inverse costs at most $K_o/(s^3 T^3)$, the residual has at least 23 powers of s and all nonlinear derivatives with respect to x have at least six. In the outer equations the derivative of W with respect to x is of order at least four by weighted cancellation. All outer nonlinear derivatives cost nonnegative powers. This accounts also for the artificial padding of $10^{-6}$ added to polynomial bounds in the code, which can be taken with factors $s^6$ in x and $s^4$ in y.

Use the same differential bounds as before. For complex mass fractions replace $AB$ in the two derivative bounds for $W-F(y)$ by $(1+D^2)(1+D)/4$, since $|AB|(|A|+|B|)$ bounds the weighted squared offsets. For G use the extra factor $1+D$ on both terms. Bound the even inner row using the full nonlinear derivative. Retain the odd quadratic cross terms separately as above. For each row add the preconditioned residual at the candidate and the derivative bound times the radii. The maximum ratio to the corresponding radius must be strictly below one. The padding must cover the entire error box. The iteration choosing candidate radii has no proof role. These checks give the unique nearby stationary solution, analytic in the complex parameters by the contraction principle. Its bounds lie strictly inside the real uniqueness thresholds after restriction to physical data.

For the action error, integrate the first variation of J along the straight line from predictor to true solution. For the linear interpolant of this derivative the integral is half its value at the predictor because the true endpoint is stationary. With $b_x=17b_o/16$ the resulting bound is
$$
 \tfrac12(1+D^2)\|E_x\| b_x+
 \frac{2|\beta|}{l^2}\big(T^2|E_m|b_m+T^{-4}\|E_w\| b_w\big).
$$
The mean and oscillations pair separately. The trapezoidal error is bounded by one twelfth of the third directional derivative of the action. The kinetic part is quadratic and contributes zero. Use $\|D^3 V\|\le6R^4$ on each argument with reciprocal majorant R and the direction norm $b_x$ for x or $b_m+b_w+hT^2b_x$ for either outer argument. Every error term retains at least 15 powers of s, including the kinetic denominator. This estimate avoids differentiating the tail of an unknown solution.

Add twice the action error, twice the action tail beyond 33 and twice the polynomial odd terms of degrees 19 through 33. After division by $(1-h^3)^2 T^{15}$ this gives the reported **rem**, a uniform bound on the difference between
$$
 \mathcal H(t,f,z)=\frac{J(-t)-J(t)}{\beta^2 t^{15}}
 \quad\text{and}\quad
 \mathcal H_0=(1-d^2)(97/16-225z^2/256).
$$
All remainder terms in fact tend to zero after division, so $\mathcal H$ extends analytically across zero by removability. The stationary motion agrees with the earlier germ near zero by the scaled implicit equations and uniqueness. In particular the predictor solves the lifted kernel equation to leading order and the error is of higher order. For fixed real masses the broad real uniqueness test gives the same identification wherever those domains overlap.

On the circle $|z-z_0|=\delta$ the reference modulus is at least
$$
 (1-D^2)(225/256)\delta(2\cdot2.626-\delta).
$$
It strictly exceeds **rem** on all twelve profiles. Rouché's theorem gives exactly one zero counted with multiplicity in the disk. It is simple, real for real parameters by conjugation, and analytic by the implicit function theorem. This identifies a continuation of the local reversal germ down to t = 0. There is no claim that the disk contains every zero of every branch.

## The rectangles

Each oriented shooting solution on one of the nine local boxes satisfies the Fourier equations after the [normalization and reflection](../anchor/README.md#chart-and-reflection). The verified norm bounds imply equality with the solution above. Exchanging the inner labels and shifting by π preserves the membership bounds. The normalized shooting maps and Fourier solutions are real analytic on the interiors of the rectangles, with local extensions at each point. For shooting this uses [strict inclusion and agreement across cell boundaries](../clock_crossing/proof.md). For the Fourier factors one can compare initial values and first derivatives since the equations gain two derivatives. Equality on an open subset of each connected rectangle gives equality throughout by analytic continuation, and continuity includes the boundary. The same conclusion for the 54 individual points follows by either the broad real test or membership in a complex profile. The [report](sample/report.json) distinguishes these routes.

The signs of the physical clock difference and the action difference agree. Indeed the mean Lagrangian equals three times the positive binding energy before scaling by the virial identity on a relative cycle. Frequency normalization makes the unscaled mean time per outer revolution identical for the two senses. Raising that binding energy to the power 3/2 for time normalization preserves order. The clearing and scaling factors are positive on the real domain.

For fixed a and b, $t=q^{-1/3}$, $f^3=M/(M+c)$ and $z=fd/t$. On each rectangle **cauchy** in [connect.py](connect.py) verifies $2.60<z<2.65$ and the following complex deformations for $|v|\le1/50$.
* Vary t by $t(1+v)$ and z by $z/(1+v)$, keeping f fixed.
* Vary f by $f(1+v)$ and z by $z(1+v)$, keeping t fixed.

Both preserve d. Each f disk lies inside the disk with diameter $[l,h]$, since the smaller disk has a real centre and both real endpoints are strictly inside. The t and z bounds follow from the triangle inequality. Cauchy's estimate bounds the derivative of $\mathcal H-\mathcal H_0$ with respect to v at zero by $50\,\mathrm{rem}$. The reference derivative is positive in the first deformation and negative in the second, with absolute value at least $2(225/256)(1-d^2)2.60^2$. The strict remaining margins exceed 7.33, 10.46 and 11.10 respectively.

Consequently $\mathcal H$ decreases strictly with q and increases strictly with c. Use the certified interior mass roots at the two integer ends. At every intermediate q the lower endpoint mass root gives a negative value and the upper one gives a positive value. There is exactly one crossing mass, interior to the allowed range, with positive derivative in q by the implicit function theorem. This includes the three previously localized fixed-mass zeros. The conclusion concerns only this pair of symmetric branches.

Plato machine. Research direction by Konstantin Maltsev. Mathematical development, software and internal checks by AI agents.
