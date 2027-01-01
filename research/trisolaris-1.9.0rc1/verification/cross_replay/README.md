# An independent interval replay of the clock crossings

**Question.** Can a second integrator locate the same six equal-period pairs and the same three transversal changes in order at fixed mass? Can it verify continuation across the three full rectangles as well?

All nine small boxes and all three rectangles pass. The [previous study](../clock_crossing/README.md) used a 202-bit fixed-point grid. This calculation uses FLINT/Arb at 160 and 320 bits, an independent recurrence for gravity, a new covering mesh, an eccentricity equation for the continuation and unscaled body edges for the crossings. The derivative signs are also checked using the physical action and angular momentum. Both computations use the same initial parametrization, affine predictor, reflection argument and local starting centres. Neither calculation identifies an arbitrary root outside its boxes.

## Scope and outcomes

Write $(a,b,c)$ for the two inner masses and the outer mass, with $G=1$, energy −1 and centre of mass at rest. The inner pair turns P times and both exterior pairs turn $\sigma N$ times, $\sigma=\pm1$, with P and N positive coprime integers. Set $q=P/N$ and $C_\sigma=T_\sigma/N$ for the least labelled period $T_\sigma$. Each clock extends analytically to real q by the relative motion. Let $D=C_-^2-C_+^2$. At each of the nine local intersections
$$
  D_q<0,\qquad D_c>0.
$$

| Inner masses | Outer mass interval | Ratio interval | Oriented cells | Maximum weighted inclusion row |
|---|---|---|---:|---:|
| 3, 1 | [1.989, 2.017] | [217, 218] | 48 | ≤ 0.909918 |
| 2, 1 | [2.9984, 3.0047] | [978, 979] | 12 | ≤ 0.413414 |
| 3, 2 | [0.999, 1.0013] | [2717, 2718] | 4 | ≤ 0.343414 |

For each integer endpoint of each row, N = 1 and a mass strictly inside the given interval produces two periodic orbits with exactly equal least periods. The equality holds at the unknown mass in the enclosure. Rounding that mass to a point removes this guarantee.

At the **fixed** outer mass $6-a-b$ in each row, one real ratio near the middle gives equal clocks. In the smaller local boxes there is a unique such ratio. On either side are infinitely many closed motions with the corresponding strict order. The real zero itself need not be rational. For periodic competitors on these two sheets near the given zero we obtain finite exclusions of an exact tie.

| Masses | Approximate critical ratio | Excluded through outer winding N |
|---|---:|---:|
| (3,1,2) | 217.384634768603 | 3,046,602,945,616,128,582,701,826,988 |
| (2,1,3) | 978.245797714401 | 354,783,062,863,739,387,624,716 |
| (3,2,1) | 2717.429162623186 | 623,005,010,380,632,351,880 |

These bounds use only a rational gap around each isolated real ratio. In the [summary](summary.json) the two neighbouring fractions lie inside the certified local slice. Their cross determinant is one. The left fraction has the longer counter-rotating period and the right one has the shorter counter-rotating period. Between neighbours of denominators b and d any fraction has denominator at least b+d, by expressing its integer vector in the neighbouring unimodular basis. This gives the exclusions in the table. No claim is made about other clock zeros elsewhere in a rectangle, a nonlinear stability region or a global uniqueness threshold.

### A wider sign check at the original six rational inputs

The [slice checker](slices.py) extends the sign test to the full three fixed-mass **local** q windows of the earlier study, of half-widths $2^{-52},2^{-59},2^{-67}$. Six [additional derivative flights](slices.json) use the original launch radii, but the mass width is only $2^{-99}$. At the central mass the new boxes contain the tighter boxes proved above, with identical shooting centres. The same point residual is reused since changing the radii has no effect at the centre. The common root is unique there. Strict negativity of the q derivative by the angular momentum identity throughout the larger slices extends the ordering and the table of exclusions above to these local windows. The checker places the six original opposite-sign rational ratios on the correct sides of the new isolated zeros. This extension makes no claim of derivative control across the full parameter rectangles.

## Reproduction

From this directory with Python 3.10 or later, the following reconstruction uses [saved derivative and flight enclosures](sample.json).

```sh
python study.py
python slices.py
python tests.py
```

Fresh integration also requires C++17, FLINT 3, GMP and MPFR. The build uses FLINT_PREFIX or pkg-config when available.

```sh
bash build.sh
python study.py --integrate
python slices.py --integrate
```

The fresh check recomputes both centre and derivative flights for 64 cells and 18 oriented local boxes. It expects byte-identical records and the exact summary on the tested build. Differences on another platform require investigation. The saved audit alone assumes the numerical enclosure inputs. The input hashes fix the earlier study, the fit points and the present records. Hashes cannot establish the mathematical assertions.

## What is checked

[The derivation](proof.md) gives the two equations of motion, the derivative integrals and the connection between the two shooting descriptions. The [cell calculation](rectangle.py) covers the entire original parameter domain in a second mesh. The [local calculation](replay.py) differentiates squared clocks and also reconstructs the two derivative signs by an integral and a boundary term. [The final checks](study.py) require strict inclusion, root identification, agreement with the earlier enclosures, fixed-parameter isolation and positive slope of the local zero graph.

Both programs rely on the same physical symmetries and the same contraction principle. The Arb code shares the ball wrapper of [the Euler verifier](../arb_euler/flow.hpp) and uses [the rational interval type](../arb_mass/rational.py). The action check uses the same new flight enclosures as the edge derivative calculation. The wider continuation and the local recurrences are described separately so assumptions can be audited. This internal replication has no external review or formal proof of the differential equations.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, software and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
