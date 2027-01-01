# Independent check of the zero-momentum fold

For three planar Newtonian point masses (1, 1, m) at G = 1, a small symmetric shooting domain centred on the decimal inputs of the [original study](../zero_periodic/README.md) admits an independent calculation in Jacobi variables. It verifies the change in the **number of roots** and gives simultaneous laws for the **period gap and linear stability**. Numerical records are [here](records.json) and the [summary](result.json) rounds endpoints outwards.

Let x denote the first launch coordinate and let the left and right roots be ordered by x. Time and periods are reported at energy −1. The new enclosure of the critical mass is
$$
 1.000040300578287262126893018864762442033382
 \le m_c\le
 1.000040300578287262126893018864762442043635 .
$$
For $0<d=m_c-m\le10^{-28}$ there are precisely two solutions in the specified box. At the critical mass there is one, and above it there are none there. The following estimates hold **throughout** the two-root strip:
$$
 5.86350 < \frac{T_L-T_R}{d^{3/2}} < 5.86359,\qquad
 0.87857 < \frac{s_L-2}{\sqrt d},\ \frac{2-s_R}{\sqrt d} < 0.88508 .
$$
Here $s_L,s_R$ denote the larger of the two reduced planar reciprocal indices on their respective branches. The bound applies separately to each quotient. Thus the left solution has a positive real unstable multiplier, the right solution is simple elliptic, and a reciprocal pair reaches +1 at the merger. The remaining index lies strictly between −0.603 and −0.584 throughout. The [spectral argument](spectrum.md) uses the determinant of the half-return map on the symmetry quotient. In particular the index split is of order $d^{1/2}$, whereas the period split is of order $d^{3/2}$. For either of the two multipliers approaching one from each side the corresponding distance from one lies strictly between $0.937d^{1/4}$ and $0.941d^{1/4}$. Neither conclusion establishes nonlinear stability.

At the fixed rational mass 1.000040300578287262126893018854 the two individual integrations give
$$
 2.0702676853\,10^{-43}<T_L-T_R<2.0702676860\,10^{-43}.
$$
At 1.000040300578287262126893018875 the count in the box is zero. Separate local pairs with the same period order and spectral split have also been checked at masses 1 and 1.00003, in both cases throughout a mass half-width $2^{-82}$. The local fold analysis does not continue its two roots across the intervening range.

## Reproduce

Run in this directory. Python 3.10 or later suffices for the arithmetic. The native calculation uses Clang with support for signed 640-bit integers and a C++17 library. It does not use FLINT or other numerical libraries.

```sh
python verify.py
python compare.py
bash build.sh
python tests.py
python verify.py --closest
python verify.py --integrate
```

Profiles use three fixed orders and between 126 and 496 steps per half flight. The first check takes the 20 independently generated flight records as inputs. The last two commands rerun four or all 20 flights, respectively, and demand byte equality. The four-flight mode repeats the point and full derivative box for each solution nearest the fold. It still assumes the uniform graph and the other witnesses.

**Independence.** The verifier reads only the numerical launch arguments from [the earlier records](../zero_periodic/receipts.json), with a separate digest for those inputs. It uses a different coordinate system, shooting equation, time and parameter recurrences, fixed-point arithmetic, step profiles, critical-point test, mass integral and linear determinant calculation. Common inputs include the Newtonian equations, normalization, symmetry, selected starts and basic Taylor inclusion principle. [The optional comparison](compare.py) imports the first audit to identify common roots **after** the new calculation. Neither program is a formalization of the written arguments. Independent computational routes within this project do not replace external peer review.

## Coordinates and closure

Write $a=(q_2-q_1)/2,\ b=(q_1+q_2)/2-q_3$, $\alpha=m/(2+m)$, $F(z)=z/|z|^3$. In the centre-of-mass frame the positions are $\alpha b-a,\alpha b+a,-(1-\alpha)b$. Initially $a=(1,0)$, $b=a'=0$, $b'=3(x,y)$. Write $U_0=1/2+2m$ and $e=U_0-9\alpha(x^2+y^2)$. The energy is $-e$ and the total angular momentum is identically zero. The equations read
$$
 a''=-F(a)/4-\tfrac m2 [F(b+a)-F(b-a)],\qquad
 b''=-\tfrac{2+m}2 [F(b+a)+F(b-a)].
$$
The shooting residual at time h is $G=(b_x,b_y,a'_y)$. At a zero, angular momentum gives $a\wedge a'=0$, and the strict guard $a_y<0$ implies $a'=0$. The endpoints are fixed by the reversing involution $(a,b,a',b')\mapsto(a,-b,-a',b')$. Reflection in time and this involution produce a labelled solution of period $2h$. Lengths and times scale by e and $e^{3/2}$ respectively. The normalized full period is $T=2he^{3/2}$.

On each closed tube at least one velocity component is separated from zero, and every pair has positive distance. For $a\wedge b$ the verifier requires either a strict sign or a nonzero derivative. In an uncertain block the signs of the derivative and the two projections $|a|^2\pm a\cdot b$ must stay fixed. These projections determine which body is between the other two at a crossing. Opposite entrance and exit signs give a unique crossing, and the actual shooting zero supplies the two endpoint crossings. The half word including its ends is 3123. Reflection gives the complete half-open word 312312. An earlier labelled period would divide the word into identical copies, necessarily with three crossings per copy. A periodic continuous scalar cannot have exactly three simple zero crossings. Hence the reported period is least.

## Independent integration

[The kernel](kernel.cpp) uses endpoints in units of $2^{-288}$. Values are signed 320-bit integers of magnitude below $2^{316}$. Products are taken in 640 bits before outward shifts. Integer bisection bounds square roots and reciprocals. Range, containment, geometry or profile errors abort. The verifier uses exact fractions for subsequent linear solves and integer square-root bounds for radicals.

For each vector the power series for squared distance is convolved, followed by the square-root recurrence, multiplication by squared distance and series inversion of the resulting cube. The Taylor coefficients include the step powers. A closed Picard tube for the state and all requested derivatives supplies the highest-order coefficient as a Taylor–Lagrange remainder. The point kernel uses order 48. The full linear kernel uses order 35 in all eight independent variables. The graph kernel uses order 22 with first and second derivatives in $(x,y,m)$ at fixed physical time. End-time columns come directly from the vector field and its derivatives. All derivatives in parameter jets are raw, without factorials.

For the wide graph a second jet follows the dyadic centre. At node $k/n$ the broad state bound is intersected with the centre value plus a first-order mean-value enclosure using the broad derivatives in all four inputs. The h column of the state there is $k/n$ times the vector field. The same intersection tightens the first derivatives in $(x,y,m)$ using their full second derivatives and their time derivatives. Both calculations use rigorous enclosures, and the intersection propagates only certified information.

## Uniform local graph

Use the exact centre coordinates in [the summary](result.json), in order $(x,y,m,h)$. Let $R=2^{-45}$ and impose $|x-x_0|\le R/4$ and half-width R on the other three coordinates. Strictly positive e follows directly on this box. Write $w=(y,m,h)$ and $A=G_w$. Enclose the Jacobian on the whole box by direct interval integration and intersect it with a mean-value bound about the centre using the Hessian. For C the inverse of the midpoint of the resulting A enclosure, $q=\|I-CA\|_\infty<1$. The checked inequality
$$
 \|CG(x_0,w_0)\|_\infty+\|CG_x\|_\infty R/4+qR<R
$$
gives a unique analytic function w(x) on the whole interval by contraction and the implicit function theorem. At $x_0$ its displacement from $w_0$ is bounded by the first summand divided by $1-q$. This also tightens the centre Jacobian via the Hessian bound.

With $v=(1,w')$, the first and second derivatives follow from
$$
 Aw'=-G_x,\qquad Aw''=-G''[v,v].
$$
Each linear solution is enclosed by a rational approximation plus its preconditioned residual divided by $1-q$. This gives $5.42465<-m''<5.42482$. Denote the computed lower and upper bounds by L and H. If $s$ bounds $|m'(x_0)|$, then $s<L R/4$ gives one critical point with $|x_c-x_0|\le s/L$. Its height is between $m(x_0)$ and $m(x_0)+s^2/(2L)$. Both edge heights are lower than the maximum by at least $L(R/4-s/L)^2/2>10^{-28}$. These facts prove the root count.

The new critical point lies within $10^{-18}$ in every coordinate of the input centre by the tangent bounds. This places it strictly inside the previous graph box. At these solutions $a_x,a_y$ are both nonzero, so the two shooting conditions on the velocity are equivalent by angular momentum. The critical points agree by graph uniqueness. For each of the six regular inclusions, the optional comparison also checks strict containment in the first shooting box for the same mass inputs.

## Period splitting by direct quadrature

On the normalized half-flight the abbreviated action equals the full period T by the virial identity and reversal. Its endpoint variations vanish along the graph because $b=0$ and the conjugate momentum of a is zero at both ends. At fixed normalized energy Hamilton's first variation yields $T'=I m'$ with
$$
 I=\sqrt e\int_0^h\left(\frac{2|b'|^2}{(2+m)^2}+\frac1{|b-a|}+\frac1{|b+a|}\right)dt.
$$
Indeed the bracket is the explicit mass derivative of the unscaled Lagrangian at fixed velocities. Under normalization the integrand scales by $1/e$ and duration by $e^{3/2}$. The original [period study](../zero_periodic/period.md) estimates $I'$ from the endpoint jets and a bound on off-graph variation. Here the kernel integrates the entire mass derivative and all three fixed-time first partials directly by Taylor quadrature with a tube remainder. The fourth partial is the endpoint integrand. Including variation of $\sqrt e$ gives $7.24262138<I'<7.24262143$.

The horizontal distance of the two graph points at fixed mass lies between $2\sqrt{2d/H}$ and $2\sqrt{2d/L}$. The derivative of $T_L-T_R$ in d is $I_R-I_L$. Integration from zero bounds the scaled gap between $(4/3)\inf I'\sqrt{2/H}$ and $(4/3)\sup I'\sqrt{2/L}$.

For individual solutions the variable triple is $(x,y,h)$ at fixed m. The point and derivative flights use distinct meshes. The first two Jacobian columns are three times the corresponding initial-velocity columns. The h column is the endpoint field. For the wider mass domains a separate graph-jet flight bounds the mass variation of the preconditioned residual. The same strict contraction test and posterior estimate then apply uniformly.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
