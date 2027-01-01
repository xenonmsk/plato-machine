# From a validated trajectory to a Fourier uniqueness domain

Do the trajectories used in the clock comparison belong to the small solution selected by the analytic theory? A decimal agreement of periods cannot establish this. We take the **whole enclosed shooting root**, transform it to the mean-frequency coordinates of [the local theorem](../period_law/proof.md), and bound its complete Fourier series, including the infinite tail. The comparison is on the two Jacobi vectors themselves.

## Verified membership

Write $u=|n|/p$, $M=a+b$, $\beta=c/(M+c)$, $\epsilon^3=(1-\beta)u^2$. For nonintegral inverse ratio $q$, use $u=1/q$. For a complex function f on the circle, $\|f\|=\sum_{k\in\mathbb Z}|f_k|$, with $f(\theta)=\sum_k f_k e^{ik\theta}$. Use subscripts o and e for odd and even **harmonic indices**. This parity concerns frequency. In time, reflection makes the real part even and the imaginary part odd.

The following table gives outward upper bounds, each rounded up across the indicated set. The final row specifies the four strict membership thresholds used by the verifier.

| Inputs | $\|x_{\rm o}\|/u$ | $\|x_{\rm e}-1\|/u^2$ | $\left|y_0-1\right|/\epsilon^2$ | $\|y-y_0\|/\epsilon^2$ |
|---|---:|---:|---:|---:|
| [36 asymmetric motions and two further tests](receipts.csv) | 0.019449 | 0.982961 | 0.060001 | 0.00003567 |
| [16 additional motions](probe.csv) | 0.048242 | 1.126646 | 0.051193 | 0.00002466 |
| [18 oriented neighbourhoods of clock intersections](local.csv) | 0.007696 | 0.773953 | 0.060001 | 0.00000236 |
| Threshold | 0.15 | 1.5 | 0.45 | 0.05 |

Each row uses its own parameters in the normalization. The neighbourhoods cover **both signs** for all nine local tests of [the continuation calculation](../clock_crossing/proof.md). A neighbourhood certifies the bound for each actual implicit root there. The underlying initial-value enclosure also covers off-root launches, for which no periodic Fourier claim is made.

A separate diagnostic measures the eccentricity component. Let $\ell=\cos\theta-2i\sin\theta$, $r=n/p$ signed and $d=(a-b)/M$. Then
$$
 E=\frac{\langle x-1,\ell\rangle}{\langle\ell,\ell\rangle}
 =\frac{3x_{-1}-x_1}{5},\qquad
 0.88<\frac{E}{\beta d\,\epsilon r}<1.01 .
$$
All tested masses have $a>b$. The bracket holds throughout the same three datasets. The theoretical leading coefficient is $15/16$. This retrospective bound tests the coordinate and sign conventions directly on the flight. It provides no uniform expansion away from these inputs. The columns **off_odd** and **ell_scaled** bound $\|x_{\rm o}-E\ell\|/u^2$ and $|E|/(u\epsilon)$ respectively. Columns **x_tail** and **y_tail** bound the absolute Wiener tails. **x_ratio** bounds $\|x-1\|/u$.

## From membership to identity

The test is deliberately separated from the contraction argument. At a fixed set of parameters, assume the analytic equation has a unique solution in a Wiener ball with the four indicated radii or larger. The verified physical motion solves those equations and lies strictly inside the ball. Uniqueness identifies the solutions, including their clocks after common energy normalization. A smaller or differently weighted uniqueness ball needs a further comparison. Membership alone proves no uniqueness.

The same reasoning applies throughout a parameter region in which the bounds and the contraction both hold. There is also a continuation argument for wider rectangles. If two families are analytic on a connected open rectangle, one has a strict uniqueness neighbourhood, and the other lies strictly inside that neighbourhood at a common point, continuity gives equality on an open subset. The real analytic identity theorem extends equality through the rectangle. At a boundary point use the intersection with its interior and then continuity up to the boundary. For the shooting family, continuity in the Wiener norm follows already from continuity in the periodic $C^1$ norm by the tail inequality below. The local tests certify membership on parameter patches of positive width. They do not assert uniform small norms at every point of the wider rectangle.

## Chart and reflection

Use [shooting coordinates](../asymmetric/README.md) with $X(0)=Y(0)=1$ in the complex plane, inverse outer separation e and half-flight time h measured in $s=\sqrt M\,t_{\rm phys}$. A prime on X or Y indicates differentiation in s. On the exact root the relative angle advances by π, while X and Y gain $\pi+\phi,\phi$ with $\phi=\pi r/(1-r)$. Put
$$
 \omega=\frac{\pi}{(1-r)h},\quad L=\omega^{2/3},\quad
 \theta=\frac{\pi s}{h},\quad
 x(\theta)=L e^{-i\omega s}X(s),\qquad
 y(\theta)=L\frac{\epsilon}{e} e^{-ir\omega s}Y(s).
$$
Indeed Newtonian similarity scales lengths by L and time by $L^{3/2}=\omega$. The inner mean frequency in the new time is one. The external factor $\epsilon/e$ converts the initial-distance normalization to the prescribed frequency normalization. The two reflections give a common rotation $2\phi$ after time $2h$. Removing the two carrier rotations therefore gives periodic x and y with period $2\pi$ in θ. Reflection at the launch gives $x(-\theta)=\overline{x(\theta)}$ and the same for y. The Fourier coefficients are real. The normalization uses only the signed ratio, so the argument works for real ratios even when the inertial trajectory is not periodic.

## Certified integration and quadrature

For either vector Z use its scale factor F and carrier frequency ν from the formulas above. The coefficient and derivative moment of the rotating vector z are
$$
 z_k=\frac Fh\int_0^h \operatorname{Re}\!\left(e^{-i(\nu+k\pi/h)s}Z(s)\right)ds,\qquad
 D_z=\frac{F^2}{h}\left(\frac h\pi\right)^2
 \int_0^h|Z'(s)-i\nu Z(s)|^2 ds .
$$
Reflection supplies the other half of each average. The [native worker](spectrum.cpp) encloses these integrals using 96 steps and 224-bit Arb balls. It recomputes the state in the shooting chart. The gravity recurrence uses a reciprocal of squared distance followed by a square root and multiplication. The solver covers each step by strict Picard inclusion, then encloses each component by a normalized degree-23 Taylor polynomial with the order-24 Lagrange coefficient evaluated on the tube. The same procedure applies to the velocity components.

On step index m with $s=(m+\xi)h/96$, let $\delta=(\nu h+k\pi)/96$. The trigonometric quadrature precomputes integrals of $\xi^j e^{i\delta\xi}$ for $0\le j<24$. Taylor expansion through degree 23 gives denominators $i+j+1$ for the term of order i. The error in either real component is bounded by $|\delta|^{24}/(24!(25+j))$. The worker conjugates the phase to obtain the negative-exponent coefficient. The time-dependent order-24 position remainder contributes at most the sum of the absolute coordinate bounds divided by 25. For the derivative moment, multiply the two interval polynomials for the squared Cartesian components including their time-dependent remainder terms. Every monomial $\xi^j$ is nonnegative on the step. Integrating its interval coefficient with weight $1/(j+1)$ remains valid without assuming the remainder constant.

For $K=6$, Parseval and Cauchy–Schwarz give
$$
 \sum_{|j|>K}|z_j|\ \le\
 \sqrt{\frac2K\left(D_z-\sum_{|j|\le K}j^2|z_j|^2\right)}.
$$
Here $D_z$ is the mean of $|dz/d\theta|^2$ on the circle and $\sum_{|j|>K} j^{-2}\le2/K$. The rational checker uses the upper endpoint of the difference inside the square root. A strictly negative upper endpoint is an error. For each parity the whole tail is charged conservatively. The low modes and tail must also cover the real initial point. For individual point receipts they must cover the opposite alignment, computed from the independently normalized swapped launch in the source receipt. These endpoint tests are consistency checks.

## Testing a new input

A separate command integrates the shooting problem and the Fourier moments for one candidate, stores both receipts and checks the normalized inequalities. The last line also re-integrates the initial value problems and verifies the same local root.

```sh
bash ../asymmetric/build.sh
bash build.sh
python assess.py --solve 3 1 2 217 1 > example.json
python assess.py --verify example.json
python assess.py --verify example.json --integrate
```

The five integers are the ordered masses, positive inner winding and signed outer winding. The worker uses 96 shooting steps and radius $2^{-74}$. The optional four positive rational limits after `--caps` are ordered as in the table. For example, `--caps 3/20 3/2 9/20 1/20` reproduces the defaults. The status **inside** concerns only the chosen norm limits. An upper bound too large for the prescribed limit gives **unresolved**. Even in that case, a successful shooting inclusion still gives a local periodic solution. Failure of the native integration gives no mathematical exclusion.

## Reproduction and scope

Run from this directory. The stored arithmetic checks need Python 3.10 or later. The spectral worker requires C++17, FLINT 3 with Arb, MPFR and GMP. The build uses FLINT_PREFIX or pkg-config when available.

```sh
python anchor.py
python anchor.py --probes
python local.py
bash build.sh
python tests.py
python anchor.py --integrate
python anchor.py --probes --integrate
python local.py --integrate
```

The point checks bind [the original asymmetric data](../asymmetric/receipts.json), [the 163-turn case](../period_law/receipts.json) and [the additional tests](../../analysis/hypotheses/receipts.json) by their launch enclosures and receipt digests. The [local check](local.py) repeats the arithmetic of the crossing calculation and uses the entire parameter and launch boxes. The study and box indices in [the local table](local.csv) start at zero. The 175-bit dyadic endpoints in each worker input round outwards. The local worker receives the outer mass and inverse ratio by these same endpoint pairs before the four shooting coordinates.

The three stored sets are [point data](receipts.json), [additional points](probe.json) and [local data](local.json). Each **integrate** mode recomputes the spectral enclosures and checks overlap and membership anew. It assumes the source shooting existence and geometry enclosures. To remove that assumption also replay the original source workers. Neither endpoint alignment within interval bounds nor a matching digest would prove existence on its own. The spectral worker shares Arb and the basic arithmetic wrapper with the original half-turn solver.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, software and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
