# Equal periods of opposite winding types

This computer-assisted argument connects the [three period reversals](../asymmetric/README.md) to continuous families of motions. It proves local transversality at **fixed masses** and also constructs exact equal-period pairs of labelled periodic orbits by varying one mass. The two assertions have different quantifiers.

Let G = 1, energy −1, with ordered masses $(a,b,c)$. A close pair makes P positive turns and the exterior body completes N absolute turns, measured by either exterior pair winding. Use coprime P, N and let $q=P/N$. For each sense $\sigma=\pm1$ the motion constructed below has windings $(P,\sigma N,\sigma N)$. Denote the normalized time per outer revolution by $C_\sigma$. At rational q the least labelled period is $T_\sigma=N C_\sigma$. The difference under study is $D=C_- - C_+$.

## Fixed masses

**The two branches exist on each full closed rectangle in the table.** Each extends analytically in both parameters. The winding prescription is periodic at every rational ratio. For real q one may use the same short arc and reconstruct a relative motion. The analytic clock C then comes from the arc duration. A zero of D at a real ratio need not itself be a periodic orbit.

| Inner pair | Outer mass range | Ratio range | Fixed outer mass | Isolated zero of D at this mass, approximate |
|---|---|---|---:|---:|
| (3,1) | [1.989, 2.017] | [217, 218] | 2 | 217.384634768603 |
| (2,1) | [2.9984, 3.0047] | [978, 979] | 3 | 978.245797714401 |
| (3,2) | [0.999, 1.0013] | [2717, 2718] | 1 | 2717.429162623186 |

At every listed zero, $\partial_q D<0$ and $\partial_c D>0$. For fixed masses there are infinitely many rational ratios on either side of the zero, arbitrarily close to it, with the corresponding strict order of the **least physical periods**. This follows from transversality and density of rationals. No rationality assumption on the zero enters the proof.

The following examples use the same fixed masses. Each fraction is exact. For that fraction the two orbits differ in the signs of their outer windings. The sign follows by the mean value theorem in the local box. This does not require integrating billions of revolutions.

| Inner pair | P/N with $T_- > T_+$ | P/N with $T_- < T_+$ |
|---|---:|---:|
| (3,1) | 22886512384/105281187 | 26075786273/119952297 |
| (2,1) | 2088113758502/2134549173 | 1440187754588/1472214609 |
| (3,2) | 89316209542390/32867907201 | 64051370550595/23570575981 |

## Fixed integer windings

At the two integer endpoints of each ratio range take N = 1. Vary only the outer mass c. The following six **exact mass roots**, shown approximately, each give two collision-free periodic motions at the same energy and with exactly the same least labelled period. Their winding triples distinguish them even allowing a common reversal of time. No asserted equality comes from rounding two times.

| Inner pair | P | Outer mass at equality | Common period |
|---|---:|---:|---:|
| (3,1) | 217 | 1.989377513833445 | 1374.946386595510 |
| (3,1) | 218 | 2.016994440673000 | 1382.436547924892 |
| (2,1) | 978 | 2.998492434622858 | 3742.359663149463 |
| (2,1) | 979 | 3.004625792362364 | 3746.387014550864 |
| (3,2) | 2717 | 0.999052302203126 | 39910.065495066395 |
| (3,2) | 2718 | 1.001260550521245 | 39925.196520279478 |

**Scope.** Continuation covers the full rectangles. The uniqueness of a clock zero and the derivative signs apply only on the nine small boxes in [the results](results.json). The six mass roots and three ratio roots need not lie on one connected component of the zero set. No absence of additional crossings elsewhere is claimed. The shooting solution on each sheet is unique only in the stated affine tube. The total angular momentum has the sign of the outer winding on each entire validated sheet. This excludes zero angular momentum inside the two specified tubes. Other families are unrestricted. They do not identify the entire analytic germ in the [small-contrast argument](../period_law/README.md).

The local half-widths $(\delta q,\delta c)$ in the three rows are $(2^{-52},2^{-56})$, $(2^{-59},2^{-65})$, and $(2^{-67},2^{-74})$. Displayed approximations are for reading only. The exact centres and directed bounds in the machine-readable report should be used in calculations. Each local box contains a graph $c_*(q)$ with strictly positive slope and both signs of D on opposite mass faces. This also supplies infinitely many periodic equal-clock pairs as q ranges over rational points with the mass adjusted along a graph.

## Finite exclusions at the exact masses

On each small fixed-mass slice, [gaps.py](gaps.py) bounds the first possible external winding for an exact tie. The bracket of each real zero lies strictly between two fractions with cross determinant one. Any fraction between them has denominator at least the sum of their denominators, since its integer vector is a positive integral linear combination of the neighbours. Thus equality is excluded in these local slices through N = 489,252,611,919,574,990 for (3,1,2), 5,626,264,346,645,173 for (2,1,3) and 310,483,344,513,779 for (3,2,1). This is a finite statement and uses the same zero enclosures.

## Reproduction and inverse query

Run the following in this directory with Python 3.10 or later. Stored mode uses [the archived flow enclosures](receipts.json) as inputs and recomputes the rational inequalities and tables.


```sh
python verify.py
python gaps.py
python tests.py
python lookup.py 3 1 2 22886512384 105281187
```

The five query arguments are the ordered masses and the two positive primitive winding counts. The output contains the two initial-condition boxes in energy −1 units with abscissae and vertical velocities in label order. The remaining components vanish. They enclose the periodic initial conditions. An arbitrary point in either box need not be periodic. The tool abstains from ordering the clocks outside the small derivative boxes and from conclusions outside the verified parameter cover.

Full replay of the 152 oriented continuation cells and 18 oriented local boxes requires Clang with 512-bit integer support, as in [the fixed-point verifier](../annulus_check/README.md).

```sh
bash build.sh
python verify.py --integrate
python tests.py
```

The interval evaluations use exact integer endpoints at scale 2²⁰² and rational postprocessing. The numerical mode of [the exploratory solver](discover.py) is only for generating centres. Its rounded Newton steps carry no proof weight. The [derivation](proof.md) gives the assumptions, physical interpretation and verification steps. This study has internal checks and uses one interval implementation for the rectangular continuation and transverse derivatives.

Plato machine. Research direction and coordination by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
