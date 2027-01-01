# Which fixed masses admit a zero-momentum periodic motion?

**Domain.** Use the planar [quarter family](../hierarchy/README.md), with G = 1, centre of mass at rest, masses $(1,1,m)$ and energy −1. The initial axes, labels and symmetric shooting box are fixed. Let $0<u\le1/48$ and put $r=-u$, $x=u^{1/3}$. Here r may be real. Each quarter is well defined even without inertial closure. The [independent cover](../annulus_check/README.md) also validates those shooting roots. The sensitivities in this study use the Arb formulation.

**Conclusion.** There is a single analytic, strictly increasing cancelling mass $m=f(u)$ on this branch. Its range is $(0,m_*]$, where
$$
0.1406346264317653760341048242 \le m_* \le 0.1406346264317653760341048243 .
$$
At **fixed** $0<m\le m_*$ exactly one retrograde frequency ratio in this family gives zero total angular momentum. For larger masses there is none. Positive ratios cannot cancel. The selected orbit closes in the inertial frame exactly when $u=f^{-1}(m)$ is rational. In particular this construction cannot give infinitely many different primitive zero-momentum winding ratios at the same mass.

The resonant masses form a countable dense set of measure zero in the admissible mass interval. The other masses give quasiperiodic inertial motion at zero momentum. There is no exclusion here for other symmetries, other shooting boxes or other regions of phase space.

## Proof of injectivity

Use $\alpha=m/(2+m)$ and the shooting variables $(v,W,M,h)$ of the parameter study. With positive v, W, M the sign of total angular momentum is the sign of
$$
 B(x,m)=\log\left(\frac{x[4(2+m)]^{1/3}vM^2}{4mW}\right).
$$
See [the angular momentum calculation](../annulus_check/zero.md). The bracket $(7x/16,3x/5)$ contains a zero for each x. Outside that bracket the signs follow from the same uniform inequalities, since $m/(2+m)^{1/3}$ is strictly increasing. Thus every zero lies at $\alpha<1/4$. The original sign argument extends to real r because the shooting proof and initial momenta require no periodicity.

Within the entire negative half and $0<\alpha\le1/4$ the [four derivative enclosures](sample) give
$$
 0.6077<\partial_{\log x} B<1.3913,\qquad
 -1.0162<\partial_{\log m} B<-0.9004 .
$$
The unique zero therefore varies analytically and satisfies $0.597<d\log m/d\log x<1.546$. Since $f(u)>7u^{1/3}/16$ this implies
$$
 f'(u)>\frac{6077}{10162}\frac7{48}u^{-2/3}>1.14 .
$$
The mass enclosure at the upper endpoint comes from the [locally checked solution](../hierarchy/sample/zero.json) with $(p,n)=(48,-1)$. The transformed root lies strictly inside the family box, as tested by [cancel.py](../hierarchy/cancel.py). This identifies the same cancelling mass by uniqueness. In particular, two distinct resonant masses with reduced denominators at most P have distance greater than $1.14/P^2$.

## How to verify the derivative bounds

In [the parameter integrator](sensitivity.hpp) we differentiate at fixed shooting unknowns. The log-x column has $r'=3r$, $\varepsilon'=2\varepsilon$. The log-m column has $\alpha'=\alpha(1-\alpha)$ and $\varepsilon'=-\alpha\varepsilon/3$. All other external derivatives vanish. As in the original flow, the integral of the external tidal derivative is enclosed with its integration coordinate fixed in each Taylor jet. The two external parameters use the same time and parameter boxes as cells 0, 4, 8 and 12 in [the primary cover](../hierarchy/sample/region.json).

The final time h is an independent variable, held fixed for the external columns. In particular the time derivative column with respect to τ in the original Jacobian is exactly the derivative with respect to h. Only the constraint angle $\phi=\pi r/(2(1-r))$ moves explicitly. Its log-x derivative is $3\phi/(1-r)$. Differentiate $\sin\phi/r=(\pi/(2(1-r)))\operatorname{sinc}\phi$ using $|\operatorname{sinc}'\phi|\le|\phi|/3$ by integration. The bound is regular at zero.

If P denotes either external column, A the shooting Jacobian and C its recorded point preconditioner, the [rational verifier](monotone.py) encloses the unique solution of
$$
 z=(I-CA)z-CP .
$$
The weighted contraction of $I-CA$ has already been checked. A candidate derivative box is accepted only after a strict inclusion using fractions. Add $z_v/v+2z_M/M-z_W/W$ to the explicit log derivatives 1 and $-1+\alpha/3$ respectively. Endpoint enclosures are extended to zero only for bounding purposes.

## Inertial closure and the syzygy word

Successive reflections advance the state by four quarters and rotate both Jacobi vectors and their velocities through $4\phi$. The relative angle increases strictly by $2\pi$ during these quarters. It can therefore return modulo $2\pi$ only at multiples of this block. All three labels are retained. Inertial closure is equivalent to rationality of $4\phi/(2\pi)=-u/(1+u)$, equivalently of u. For reduced $u=j/p>0$, closure takes exactly $p+j$ blocks. The windings are $(p,-j,-j)$. In normalized units the period uses the binding energy of this particular solution.

For irrational u, rotate the entire state at constant rate $-\phi/h$ in auxiliary time. The resulting state is periodic with period $4h$. Undoing this rotation gives a two-frequency motion. Its torus parametrization is injective since the relative angle recovers the phase modulo one block and the inner vector then recovers the common rotation. The physical phase is dense on this torus. The periodic virial argument for normalization still applies to the moment of inertia, which repeats at every block. Distances are bounded away from zero at each fixed ratio. The pointwise potential repeats, and no simultaneous stop is possible.

The only syzygies occur at relative angles that are integer multiples of π. They are transverse and equally spaced by two quarters. The external body stays outside the inner pair at alignment, so the middle labels alternate, starting with 2. With a half-open time convention the raw word of the periodic motion is $(21)^{p+j}$. There are no stutters or cancellations to remove.

The same derivative bounds lead to a [discrete optimization of time per relative turn](optimum.md).

## A census with mass, topology and a finite cutoff

Take third mass in the open interval $(1/10,1/8)$, n negative and the *inner* winding at most P. On this branch each reduced fraction $j/p$ with $f^{-1}(1/10)<j/p<f^{-1}(1/8)$ selects exactly one third mass. Each selected mass occurs once. These are exact counts in the stated representative family, not a catalogue of separately integrated points. This cutoff differs from bounding the number of relative revolutions $p+j$ in [the inverse study](../fixed_j/README.md).

| P | Distinct resonant third masses |
|---:|---:|
| 100 | 33 |
| 10,000 | 215,884 |
| 1,000,000 | 2,158,742,321 |
| 1,000,000,000 | 2,158,742,479,762,669 |

Both endpoints use verified fixed-mass flights with strict inclusion in the quarter family. Their gaps between adjacent fractions have no denominator at most P. In fact a fraction strictly inside a gap with determinant one has denominator at least the sum of the two endpoint denominators, by the positive integral combination of the adjacent integer vectors. Thus both endpoint floor functions are known for every denominator up to P.

For slopes a and b at the two endpoints, sum $\lfloor bp\rfloor-\lfloor ap\rfloor$ over $p\le P$ to get the count D(P) allowing common factors. Remove multiples by Möbius inversion. The [second computation](count_check.py) instead subtracts all repeats using $N(P)=D(P)-\sum_{j=2}^P N(\lfloor P/j\rfloor)$. It replaces the mediants by the left endpoints and counts horizontal rows. Both use the same certified ratio enclosures. The two methods agree on all four integers above. In general the leading count is $3(b-a)P^2/\pi^2+O(P\log P)$ by the elementary divisor sum. The limiting fraction of all the resonant masses below m is $48 f^{-1}(m)$, asymptotic to $384m^3$ near zero.

## Reproduction

Run from this directory. The first commands use stored flight enclosures. For fresh sensitivity columns the worker uses the [same native dependencies](../annuli/README.md#reproduction). It needs the primary Jacobian enclosures from [the forward cover](../hierarchy/README.md). Separate checks establish the [fixed-mass endpoints](../fixed_j/README.md).

```sh
python monotone.py
python census.py --mass 1/10 1/8 --pmax 1000000000
python count_check.py
python tests.py
bash build.sh
python monotone.py --integrate
```

The arithmetic audit checks implications of stored derivative enclosures. It does not formally verify the ODE code. A failed inclusion or unresolved mass boundary must be reported as unknown.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.

## A sign margin at a fixed mass

At $m=1/8$ the [fixed-mass solution](../fixed_j/results.json) gives an interval I for u. Take its strict bracketing Farey neighbours a and b in [gap.py](gap.py) and put $g=\min(\inf I-a,b-\sup I)$. For every rational u in this branch with denominator up to 17,395,127,200,652,768,899,529 we have $|B|\ge z=16(6077/10000)g$. Indeed the derivative of B with respect to u is at least $0.6077/(3u)$ and every such rational lies outside the gap. For initial binding energy e the physical moment at energy −1 is
$$
 |J|=v\sqrt{e/2}\,|1-\exp(-B)|\ge\frac{12}{25}\frac{z}{1+z}>8.766\,10^{-45}.
$$
Here $2e=\bar U>1/1.042$ by the forward cover. The positive outer sense adds to the inner momentum. This exclusion is finite. It cannot prove irrationality of the cancelling frequency at 1/8.

A small change of mass is decisive. Allowing $1/8\pm10^{-6}$ gives the [shortest return in the inverse branch](../fixed_j/README.md) with $(p,n)=(2309,-34)$. The [additional direct solution](sample/nearest.json) eliminates m by imposing zero momentum. It gives $0.1249994000787159551995892833\le m\le 0.1249994000787159551995892834$ and $3707.3498708305966266726261552\le T\le3707.3498708305966266726261553$. The shooting root belongs to the common box. Uniqueness of the cancelling mass at this u identifies it with the inverse solution. The orbit has 4,686 raw syzygies.

```sh
python gap.py --mass 1/8
bash ../annuli/build.sh
python ../hierarchy/cancel.py --pair 2309 -34
```
