# Zero angular momentum at a fixed mass

For masses $(1,1,m)$, $0<m\le13/80$, the [shooting argument](proof.md) gives one and only one normalized launch in a specified box with zero total angular momentum and the two stated reversing symmetries. The resulting motion is collision-free, has no simultaneous stop and repeats up to a rotation. **A periodic return in the inertial frame requires an additional arithmetic condition.** All times and physical launches below use $G=1$, energy −1 and a stationary centre of mass.

Let $\rho$ be the magnitude of the retrograde outer rotation in turns per cycle of the relative angle. The [interval calculation](receipts.json) and the written reduction give

$$
 18m^2<\rho'(m)<26m^2,\qquad \rho(m)/m^3\ \longrightarrow\ 8.
$$

This has the following consequences for this branch.

* The motion is periodic exactly when $\rho=k/d$ is rational. In lowest terms the inertial windings are $(d-k,-k,-k)$. A specified winding triple occurs at **at most one mass**. The periodic masses are countable and dense. At every other mass the orbit is dense on an invariant two-torus. This uses rotation symmetry and gives no stability conclusion.
* All zero-angular-momentum solutions from the [prior family](../hierarchy/README.md) with $|n|/p\le1/48$ are inside the new uniqueness box. Its limiting mass at $|n|/p=1/48$ lies in $[0.1406346264317653760341048242,0.1406346264317653760341048243]$. Larger masses, in particular three unit masses, cannot give zero momentum **in that prior family**. The new calculation continues beyond that edge.
* At fixed $m=1/8$ a labelled period of at most **27,929,771,510,080,208,585,770** is impossible in the box. Irrationality of this particular rotation is unresolved. Eleven [fixed input masses](results.json) have certified exclusion times and inertial launches. Nine pass direct containment in the prior family.
* In the interval $1/16\le m\le1/8$, the exact numbers of primitive periodic winding types with relative winding $d\le10^4,10^6,10^7$ are **383,807**, **3,836,320,863**, **383,632,128,621**, respectively. Each type uses its own mass. These counts follow from an arithmetic argument over the entire interval of masses. The individual launches are not enumerated.

## How much does uncertainty in the mass matter?

At precisely $1/8$ the target $(2309,-34,-34)$ is excluded. With tolerance $10^{-6}$ it gives the unique shortest-period motion of this family in that interval. The next possible least period exceeds 3708.919. The same procedure works down to a tolerance of $10^{-36}$ in the recorded examples. The first column gives the half-width around $1/8$. A lower and upper bound on the shortest period is rounded outwards in the final column.

| Half-width | Smallest relative winding d | Outer turns k | Shortest physical period |
|---:|---:|---:|---:|
| $10^{-6}$ | 2,343 | 34 | [3707.3369, 3707.3636] |
| $10^{-12}$ | 1,802,431 | 26,156 | [2852002.99581, 2852002.99584] |
| $10^{-18}$ | 683,983,561 | 9,925,636 | [1082273421.32354786, 1082273421.32354788] |
| $10^{-24}$ | 2,937,554,784,078 | 42,628,362,989 | [4648119703112.94218, 4648119703112.94220] |
| $10^{-30}$ | 1,896,562,413,559,376 | 27,521,989,184,579 | [3000947989269805.53412, 3000947989269805.53413] |
| $10^{-36}$ | 651,950,025,578,086,959 | 9,460,780,950,083,069 | [1031586466322062260.42339, 1031586466322062260.42340] |

The numerators come from the mediant of two exact neighbouring fractions. Monotonicity certifies an interior mass attaining that rotation. The checker proves that the smallest relative winding really gives the shortest **physical** period across each of these six windows. In general the two orderings might differ.

## Replay and inverse queries

Run from this directory using Python 3.10 or later. For an archive-only audit use

```sh
python verify.py
python control.py
python tests.py
python query.py 1/8 1/8 --target 2309 -34
python query.py 0.124999 0.125001 --target 2309 -34
python query.py 1/16 1/8 --through 10000000
```

The [query tool](query.py) takes two positive mass bounds, an optional coprime pair p, n and an optional relative winding cap up to $10^8$. Use identical bounds for a fixed mass. It gives a lower and upper count and a separate decision on the requested target. The cap applies only to the count. Endpoint uncertainty can give an unresolved decision. A mass absent from the stored table requires a native solve. Decimal inputs are exact rationals with reduced denominators below $10^{48}$.

For fresh enclosures use C++17, FLINT 3 with Arb, MPFR and GMP. The build reads FLINT_PREFIX or pkg-config.

```sh
bash build.sh
python tests.py
python verify.py --integrate
python verify.py --mass 1/8 > launch.json
```

The fixed-mass output uses three x positions and three y velocities in body order. The other components vanish. Only an exact solution inside the enclosure has the proved dynamics. The [Cartesian check](control.py) separately integrates the decimal midpoints for one relative cycle, including its rotation. Its largest absolute discrepancy over eleven launches was less than $5.4\times10^{-30}$. It is a numerical control with no rigorous error estimate.

The full replay compares outward decimal endpoints at the archived precision. A difference in arithmetic across builds requires rechecking the interval overlap and winding decisions. The archived threshold also assumes the earlier mass-elimination flight for winding (48,−1,−1).

The solver shares interval Taylor primitives with the [annulus verifier](../annuli/README.md). The coordinate choice, boundary conditions, mass derivative and return arithmetic differ. The stored audit assumes the flow and derivative bounds. The mass-dependent dynamics have one validated integration implementation. No result here determines the shortest period outside the specified branch.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
