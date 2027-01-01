# A second interval calculation for hierarchical triples

The [individual verifier](check.py) and [parameter verifier](cover.py) share an integer implementation written separately from the Arb workers. Neither reads the other implementation's Jacobians, inverse matrices or step enclosures as proof inputs. Both use the same reflection construction and the same mathematical principle of contraction. This is an independent computational route within the project. It is subject to compiler, mathematical and software review.

| Calculation | Scope | Result |
|---|---|---|
| [Directed edges](edge.json) | Thirty unit-mass motions, both rotation senses | All 30 have strict inclusions in concentric boxes of radius $2^{-113}$ inside the primary $2^{-112}$ boxes. The largest normalized inclusion bound is below $1.328\times10^{-13}$. |
| Physical observables | Period, thickness, potential oscillation, thickness divided by squared winding ratio | The recomputed intervals overlap the [reference table](../annuli/sample/orbits.csv) in every entry. The period widths are below $4.51\times10^{-27}$. All 15 pairs are ordered and all eight prespecified comparisons pass. |
| [Parameter calculation](family.json) | $0<\lvert n/p\rvert\le1/48$, masses $(1,1,m)$ for every finite $m>0$ | All 32 closed parameter cells pass. The four row bounds over the entire cover are at most 0.709847, 0.515389, 0.707411 and 0.683887. Twenty-six of the unit-mass point boxes lie strictly inside this family. |

The family test establishes the shooting inclusion and geometric conditions below. It does not independently check a quantitative asymptotic expansion, population formula or extremal result for the whole parameter interval. The point verifier does check the extrema and the individual periods.

[Zero total angular momentum](zero.md) follows by varying the third mass for every counter-rotating ratio in the cover. The mass bracket shrinks toward zero with the slope.

## Reproduce

Run from this directory. Python 3.10 or later suffices for the archived records. The native code uses Clang with 512-bit integer support and the C++17 standard library. The tested configuration is Apple Clang 17 on arm64. Set CXX to a compatible Clang compiler when needed.

```sh
python check.py
python cover.py
python zero.py
bash build.sh
python tests.py
python check.py --integrate
python cover.py --integrate
```

The first two commands assume the saved flight enclosures. The last two recompute every step and require equality with the archived records. The tests include rehashed false bounds, altered input references, a gap in the parameter cover, reversed rotation, exact integer comparisons for 784 pairs of intervals, and deliberate overflow. The JSON files contain exact signed hexadecimal endpoints, each divided by $2^{202}$. Digests identify inputs and outputs.

## Arithmetic and integration

[Fixed-point arithmetic](fixed.hpp) stores endpoints in 256-bit signed integers, with magnitudes below $2^{252}$. Products and shifts for directed rounding use 512 bits. The product magnitude before rounding is below $2^{504}$. Addition, subtraction and small integer division keep intermediates within the signed word. Integer bisection gives outward reciprocals and square roots on positive intervals. A range failure aborts. Python builds angle enclosures from Machin's identity, alternating arctangent bounds and Taylor bounds for sine and cosine on $[-1/4,1/4]$.

For each separation vector z the worker first solves the series identities $d^2=z\cdot z$ and $d u=1$ coefficient by coefficient, choosing the positive root. Multiplication then gives $u^3 z$. Each first derivative is propagated through those operations. Before accepting a step of size h, the code encloses the state and requested derivatives by strict Picard inclusion on $[0,h]$. Taylor coefficients already include powers of h. The order-N coefficient over that tube bounds the Lagrange remainder to degree N−1, separately in each component. The parameter worker also uses a tube that extends in both time directions.

For centre residual f, interval Jacobian J and radii $R_i$, Python inverts the rational midpoint of J by elimination to obtain C. For all rows it requires
$$
 |(Cf)_i|+\sum_j |(I-CJ)_{ij}| R_j<R_i.
$$
This yields a unique zero in the indicated box. The last column differentiates the flight duration at fixed target angle. The point and family computations independently form their own C from their own J.

## Unscaled edges at individual winding pairs

Use $X=q_2-q_1$, $Z=q_3-q_1$, $F(a)=a/|a|^3$ and $s=\sqrt2\,t$. For three unit masses direct differences of the acceleration equations give
$$
 X''=-F(X)+(F(Z-X)-F(Z))/2,\qquad
 Z''=-F(Z)-(F(X)+F(Z-X))/2 .
$$
For each winding pair the only orbit-dependent numerical inputs are the four dyadic centre coordinates $(v,w,\varepsilon,h)$ from the [original records](../annuli/sample/receipts.json). Set $X=(1,0)$, $Z=(1/\varepsilon+1/2,0)$ and use vertical initial velocities $v,w/\varepsilon+v/2$. The new worker takes 64 steps, using order 32 at the centre and order 18 over the derivative box.

Set $A=Z-X/2$ and $b=\tan(\pi n/(2(p-n)))$. At time h the constraints are
$$
 X_x+bX_y=0,\quad X'_y-bX'_x=0,\quad A_y-bA_x=0,\quad A'_x+bA'_y=0 .
$$
The worker bounds $|X|^2$ and $|A|^2-|X|^2/4$ strictly above zero. The angular speeds of X and A have signs $+$ and $\operatorname{sgn}(n)$, and their absolute values multiplied by h stay below 3 and 1.5, respectively. Terminal orientation checks therefore fix the lifted angles. The [reflection argument](../annuli/design.md) yields windings $(p,n,n)$ with the least labelled period by coprimality. Strict negativity of the potential derivative on the interior steps and the curvature signs on both end steps give the extrema, since the exact projections force endpoint stationarity. The derivative tests use the differentiated series with factors N and $N(N-1)$ in the final tube terms. The potential at the second alignment is evaluated directly from all three terminal edge lengths.

## Family with two equal inner masses

Use the [family normalization](../hierarchy/README.md) with $r=n/p$, $\alpha=m/(2+m)$, $d^3=(1-\alpha)r^2$, $\varepsilon=dM$ and $h=\pi/(2(1-r))+\tau$. The unknowns $(v,W,M,\tau)$ have centre $(1,1,1,0)$ and radii $(214,1830,3280,350)/65536$. Partition $[-1/48,1/48]\times[0,1]$ into eight signed winding intervals by four mass intervals. Each signed interval has zero at most as an endpoint, so endpoint extrema and integer bisection enclose d. Zero winding and the two mass endpoints serve only to close the parameter domain.

The second worker solves for a scaled **displacement** $Y=(1+r^2 u,r v_o)$ with $(u,v_o,u',v_o')(0)=(0,0,0,W)$. Write $d_\pm=|Y\pm\varepsilon X/2|$ and $u_\pm=1/d_\pm$. The two outer equations are
$$
 u''=-M^3 (F_++F_-)_x/2,\qquad
 v_o''=-rM^3(F_++F_-)_y/2.
$$
To compute the tidal acceleration we use the algebraic factorization
$$
 H=\frac{2(Y\cdot X)u_+u_-(u_+^2+u_+u_-+u_-^2)}{d_++d_-},
 \qquad G=H Y-\tfrac12(u_+^3+u_-^3)X .
$$
Indeed $d_+^2-d_-^2=2\varepsilon(Y\cdot X)$, so $H=(u_-^3-u_+^3)/\varepsilon$ for nonzero separation scale. The displayed formula extends across zero. Thus $X''=-F(X)+\alpha M^3 r^2G$ with $X(0)=(1,0)$ and $X'(0)=(0,v)$. Only powers, square roots and series division enter. This avoids the need to enclose an integral of a tidal derivative.

Put $\phi=\pi r/(2(1-r))$, $b=\tan\phi$ and $\ell=b/r$ by continuous extension. The first two endpoint conditions are those of the individual verifier. The last two are
$$
 v_o-\ell(1+r^2u)=0,\qquad u'+\ell v_o'=0 .
$$
The factor $\tan\phi/\phi$ lies between 1 and $1/(1-\phi^2/2)$, using the positive derivative of $\tan x-x$ away from zero. The worker uses 64 steps of order 12 to the nominal time at the **midpoint** winding, then a signed tube covering the remaining time offset. At the centre, moving target angle and time together tightens the first two residuals. The extra angle derivatives are $X_y(1+b^2)$ and $-X'_x(1+b^2)$. Every intermediate angle lies in the same cell's angle enclosure.

Throughout the closed tubes we require $0.958<|X|<1.042$ and
$$
 0.958+1.042\varepsilon/2<|Y|<1.042-1.042\varepsilon/2 .
$$
The latter bounds imply the same open distance limits as for X throughout the external segment. Positive angular rate of X, positive angular rate of Y divided by r, positive relative rate, the two angular travel bounds and the terminal projections identify the lifts. These enclosures use each cell's full box of shooting parameters. The same reflection and coprimality argument applies to every physical rational ratio. Uniqueness on the common parameter box identifies the branch across the cell edges. For unit masses, the point-to-family comparison checks $v,w/r,\varepsilon/d,h-\pi/(2(1-r))$ by strict containment using cubes for the scale inequality.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, software and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
