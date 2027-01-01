# One reversal curve on each full parameter rectangle

Consider three Newtonian point masses in the plane, G = 1 and total energy −1. The close pair has ordered masses a and b. The exterior mass c and the ratio q of inner to absolute outer frequency vary independently in the following closed rectangles. Time is oriented so the inner winding is positive. For $q=P/N$, with P and N positive and coprime, write $T_\pm$ for the least labelled periods on the two selected branches with inertial windings $(P,\pm N,\pm N)$.

**Result.** On each rectangle there is a **single strictly increasing analytic function** $c_*(q)$ at which the two normalized clocks agree. At rational q this is an equality of the least physical periods of two distinct periodic solutions. Throughout the rectangle $T_- > T_+$ above the graph and $T_- < T_+$ below it, whenever q is rational. At irrational q the comparison uses time per outer revolution, without asserting inertial closure.

| Inner masses | q | Allowed c | Approximate c at left and right crossings |
|---|---|---|---|
| 3, 1 | [217,218] | [1.989,2.017] | 1.989377514 to 2.016994441 |
| 2, 1 | [978,979] | [2.9984,3.0047] | 2.998492435 to 3.004625792 |
| 3, 2 | [2717,2718] | [0.999,1.0013] | 0.999052302 to 1.001260551 |

This strengthens the [local crossing argument](../clock_crossing/README.md). Its nine small boxes supplied endpoint roots and derivative signs locally. The present proof controls derivatives of a **normalized action difference** throughout each full rectangle. It makes no global monotonicity claim for the unscaled difference of periods. Uniqueness concerns the stated branch pair.

## What connects the two formulations

1. [Fourier enclosures of the flights](../anchor/README.md) put 54 individual solutions and 18 oriented local boxes into explicit sets in the space of absolutely convergent Fourier series. There are 38 previously studied trajectories and 16 from the [prospective tests](../../analysis/hypotheses/README.md).
2. [Real uniqueness](proof.md#real-solutions) identifies the shooting solutions with a branch selected by the same equations as the [local analytic theory](../period_law/proof.md).
3. [Complex continuation](proof.md#analytic-comparison) gives an explicit radius down to the germ at zero slope. Rouché's theorem uses a bound on the full remainder, including the difference between the stationary action and its value on an approximate solution. It counts one simple zero in a disk of scaled inner mass contrast for each allowed parameter.
4. [Cauchy estimates](proof.md#the-rectangles) turn the remainder into uniform derivative signs on the physical rectangles. Combined with the validated endpoints they give the graph in the table. [Generate an equal-period pair](../equal_clock/README.md).

The earlier existence and nine local crossings also have a [second interval implementation](../cross_replay/README.md). The Fourier proof here has one implementation plus written analysis. A second flight solver does not independently prove the complex continuation theorem.

## Replay

Run **python connect.py** and **python tests.py** from this directory using Python 3.10 or later. The [report](sample/report.json) stores outward integer bounds with scale $10^{10}$, the three graph margins, the complex disks and each point's membership. Profiles give lower and upper f, upper t and contrast radius in thousandths. The last eight profiles pertain to the first prospective test set.

The main check recomputes the formal predictor and validates the residual, action tail, uniqueness constants and derivative margins. To repeat the integrations follow the [anchor instructions](../anchor/README.md), [continuation instructions](../clock_crossing/README.md) and the source studies linked above. The [project guide](../../docs/branch-bridge.md) describes the different levels of evidence.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
