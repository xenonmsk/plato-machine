# An interval check of the first three nearly symmetric encounters

**Plato machine · 29 December 2026 · Supplement for independent review**

This is a separate finite comparison with the most mesh-sensitive row of *Binary collision curves on the time scale of the outer fall*, with $A=96$, $\gamma=1/256$ and $k=1$. Its three collision angles are extremely close. We bracket their true values instead of taking second differences of approximate point estimates.

## Findings

Use the notation of that paper. In the launch interval $0\le a\le1$, $a=\varepsilon/(\gamma\delta)$, each of the first three windows has one collision angle. Their scaled values $a_1,a_2,a_3$ are within $10^{-25}$ of these decimals, respectively.

~~~text
0.43749892855006132449478243699161
0.43750055535255788764779463367769
0.43750380913176661994252380788433
~~~

For $\Delta f_i=f_{i+1}-f_i$, write $P_i=P(u_i)$. The following bounds are outward enclosures for the exact finite launch problem, subject to the arithmetic assumptions below.

| Quantity | Open interval |
|---|---|
| $\Delta a_1/(Q\Delta P_1)$ | $(0.99995922607,0.99995922608)$ |
| $\Delta^2 a_1/(Q\Delta^2 P_1)$ | $(0.99995921894,0.99995921895)$ |
| $4c^2d_i/D_i^2$ at $a=(a_1+a_2)/2$, for both $i=1,2$ | $(0.99989198,0.99989200)$ |
| $3c^4G_i/D_i^3$ at the same midpoint, for both $i=1,2$ | $(0.99983798,0.99983800)$ |

In particular the curvature ratio is strictly **below** one. The ordinary floating-point diagnostic prints 1.000036369 for that quantity. Its mesh change is much larger than the deviation from one. The actual second difference is strictly positive and the asymptotic theorem allows a ratio on either side of one. This changes the interpretation of the diagnostic, with no contradiction to the analytic result.

These are finite conclusions for one angular chart, three windows and the specified parameters. The test gives no uniform cutoff in $A$. Outside $0\le a\le1$ it asserts no uniqueness.

## Coordinates and mass units

Use $M=m_3=2$, $\alpha=255/512$, $\beta=257/512$ and $G=1$. Doubling all masses in the original diagnostic shortens both physical and Levi-Civita times by $\sqrt{2}$ at fixed lengths. Under this change $c$ increases by $\sqrt{2}$ and $\tau$, $u_i$ and $U_j(u_i)$ decrease by $\sqrt{2}$, because $C$ doubles and the scaled radial equation undergoes the same time change. Hence $P_i$ is unchanged, $D_i$ increases by $\sqrt{2}$, and all four ratios are invariant. This choice gives $c=1$ and regular windows of length $\pi$.

Let $x=z^2$ be the close-pair displacement, $R$ the vector from the inner mass centre to body 3, $U=\dot R$, and $f(v)=v/|v|^3$. With $b=|z|^2$, primes denoting regular time and dots physical time, the system is

$$
\begin{aligned}
 R'&=bU,& U'&=bH,\\
 H&=-4\{\beta f(R+\alpha x)+\alpha f(R-\beta x)\},&
 F&=2\{f(R-\beta x)-f(R+\alpha x)\},\\
 z''&=(E z+b\bar z F)/2,& E'&=2\operatorname{Re}(\overline{zz'} F).
\end{aligned}
$$

The time change is $dt=b\,d\sigma$. Initially $R=96i$, $z=e^{i\varepsilon/2}$, $U=z'=0$, $E=-2$. Here the differential energy equation replaces the algebraic energy elimination in the published diagnostic. We continue through isolated inner collisions in regular time. The following analytic monotonicity argument is included because two endpoint tests by themselves prove neither uniqueness nor absence of intervening obstructions.

## Explicit monotonicity

Write a subscript $e$ for a derivative in the **physical angle** $\varepsilon$ at fixed regular time. All bounds below are uniform through $3\pi<10$. Bootstrap

$$
 |z|,|z'|\le1.01,\quad |z_e|,|z'_e|\le .51,\quad
 |R-96i|\le1/16,\quad |R_e|\le .2 .
$$

Then $|x|=b<1.03$, $|x_e|,|b_e|<1.04$ and every point of the segment joining the two force arguments has norm above 94. Since $\|Df(v)\|=2/|v|^3$, direct differentiation gives

$$
\begin{array}{c|cc}
 &\text{norm}&\text{norm of angle derivative}\\ \hline
 F&.000005&.000007\\
 H&.00046&.000013\\
 U&.0048&.005\\
 E+2&.00011&.00025
\end{array}
$$

Here every entry is a strict upper bound. The force difference in $F$ uses the mean value estimate, its derivative uses the sum of the individual bounds, and the last two rows use integration over length at most 10. Integrating $R'$ and its derivative now gives strict improvements in the two outer bootstrap bounds. Integrate the forcing $z''+z$ and its angle derivative against the unit harmonic oscillator. For $z_0=e^{i\varepsilon/2}\cos\sigma$, both $z-z_0$ and its regular derivative have norm below .0006. Both angle derivatives have norm below .0017. The bootstrap closes strictly, ensuring existence and smooth dependence throughout.

Write $W=R/96$, $\phi=\arg W$ and $X+iY=e^{-i\phi/2}z$. Put $S_j=(2j-1)\pi/2$. We have

$$
 |\phi-\pi/2|<.00066,\quad |\phi'|<.000053,\quad |\phi_e|<.0021.
$$

Both rotated components and their regular derivatives differ by less than .001 from those of $e^{-i\pi/4}\cos\sigma$. Hence each has exactly one root in each window. The reference sign is fixed outside $|\sigma-S_j|\le.1$, and inside it both derivatives have magnitude greater than .69 with opposite signs. Each root lies within .002 of $S_j$. The angle derivative of the $Y$ root has magnitude below .75 by implicit differentiation.

Let $I_j$ denote inner angular momentum $L=2z\times z'$ at the $Y$ root. Since $L=2XY'+X^2\phi'$ there, factoring $X$ at its root shows that the sign of $I_j$ is that of $\sigma_{X,j}-\sigma_{Y,j}$. A zero is precisely a binary. At a separated $Y$ root the middle label is 2, and at a separated $X$ root it is 1, since the third body stays far from the pair.

For $\delta=1/96$ define

$$
 \begin{aligned}
 J&=\int_0^1 \big[(1-v)|W-\beta\delta x|^2+
                               v|W+\alpha\delta x|^2\big]^{-5/2}\,dv,\\
 P_*&=b(x\times W),\qquad D=2W\cdot x-\gamma\delta b^2,\\
 T&=\delta^{-3}L'=3P_* D J .
 \end{aligned}
$$

The last line follows by differencing the inverse cubes using the integral in $J$. Let $B=\cos^2\sigma$. The component estimates give $|x-B|,|b-B|<.0013$, $|x_e-iB|<.0041$, $|W-i|<.00066$ and $|W_e|<.0021$. Consequently

$$
\begin{array}{lll}
 |P_*-B^2|<.0034,& |(P_*)_e|<2.3,& |D|<.0041,\\
 |D_e-2B|<.0141,& .94<J<1.07,& |J_e|<.08 .
\end{array}
$$

For the last bounds use $1-.012<|W\pm d\delta x|<1+.012$ for $d=\alpha,\beta$ and differentiate under the integral. The [rational margin checks](margins.py) include the triangle estimates above. They give $|T|<.014$ and $|T_e-6B^3J|<.11$, so $T_e>5.6B^3-.11$. We have $\int_0^{S_j}B^3\,d\sigma=5 S_j/16$. The moving endpoint therefore gives

$$
 \delta^{-3}(I_j)_e \ge
 5.6(5S_j/16-.002)-.11(S_j+.002)-.014>2.
$$

This proves monotonicity, independent of the endpoint computations.

## Finite bracket verification

[The program](witness.cpp) uses 288-bit FLINT real balls and order 56 Taylor enclosures for two different meshes, 33 and 49 steps per window. It specializes the regularized integration in the companion *Distinct syzygies with identical rounded times*.

1. For each of the three printed centres it takes the two endpoints at the displayed radius in the scaled angle $a$. At each endpoint it checks the first three windows. The $j$th pair at the lower endpoint of bracket $j$ must have order 12 and at the upper endpoint order 21. By monotonicity there is a unique collision angle in each bracket. All six endpoints are checked without using a fitted asymptotic angle as a premise.
2. A seventh run starts with the full interval obtained by averaging brackets one and two. It must give the order 21 in the first window and 12 in each subsequent window. The average interval contains the true strip midpoint. The output bounds consequently hold there too.
3. A trial step of length $h$ from a state enclosure $Y$ uses a box $B_0$ satisfying $Y+[0,h]f_*(B_0)\subset\operatorname{int}B_0$ for the full regularized field $f_*$. First exit precludes a departure. Both outer denominators are strictly positive. The code uses normalized Taylor coefficients from $Y$ through order 55, and the order 56 coefficient from $B_0$ bounds the remainder by Taylor's theorem. For $q=w^{-3/2}$ the recurrence is $q_n=-\sum_{i=1}^n(2n+i)w_iq_{n-i}/(2nw_0)$. The physical clock is integrated with its last term taken from the box.
4. The program uses the unnormalized pair of components $(|R|+\bar R)z=\widehat X+i\widehat Y$ with common squared multiplier $Z=2|R|(|R|+\operatorname{Re}R)$. Each window must have a single step with both crossings. All other steps exclude both zeros. Endpoint signs and strict derivative signs prove existence and uniqueness in the crossing step. Interval Newton retains the two roots and must separate them. Each midpoint used by Newton and its final brackets lie in the step.
5. Over the span of both root brackets take enclosures $p,q$ of the squared component slopes and $s$ of the absolute root separation. Factoring the two components at their roots, the time gap belongs to $s^3(p+q)/(3Z)$ and the minimum inner distance to $s^2pq/(Z(p+q))$. These follow by integrating and minimizing the two quadratic terms on the unit interval between the roots. Strict convexity in the crossing step and derivative signs at the two roots locate the minimum between them. In the other steps $|\operatorname{Re}z|>2^{-10}$, exceeding the relevant scale. The direct gap formula needs no subtraction of nearly equal clock values.
6. The code brackets each radial parameter by bisection in the coordinate $w=\tan\theta$ and evaluates $P-1$ and $U_3$ by the rational formulas of Growing. The four displayed bounds are mandatory strict checks on the enclosed ratios.

## Reproduce

Run Python 3 and the shell script from this directory. The latter requires a C++17 compiler and FLINT 3 with GMP and MPFR. Set FLINT_PREFIX to the prefix containing include/flint and lib if needed. FLINT_LIB_DIR optionally names a dynamic library directory on macOS. The recorded run used FLINT 3.6.0.

~~~sh
python3 -IB margins.py
sh check.sh
~~~

Expect the terminal line “Both meshes passed.” The [example transcript](replay.txt) is an output. Both meshes use the same implementation. The checks are subject to the declared software assumptions. This is a project result prepared with OpenAI Codex and remains open to separate mathematical and numerical review.
