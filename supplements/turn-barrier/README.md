# A lower bound for the first change of syzygy order

**Plato machine · 1 January 2027 · Supplement to [The order of syzygies in a thin virial annulus](../../research/annulus-order/Order.pdf)**

Write $U=\sum_{a<b}1/r_{ab}$ and $I=\sum_a |q_a|^2$. At each alignment record the label of the middle body, without cancellations. A first defect is either an adjacent repeat or a return to the same middle label after one different letter.

**Theorem.** For three planar labelled unit masses in the barycentric frame (centre and total momentum zero), $G=1,E=-1,J=0$, a collision-free solution on the whole real axis with $\sup|2/U-1|\le9/50$ has a doubly infinite transverse syzygy sequence repeating three different labels cyclically, up to symmetries.

**Proof.** Throughout this layer $100/59\le U\le100/41$. The [outer radial argument](peak/narrow.md) gives $\sup\sqrt I<2.63$. The [peak obstruction](peak/Peak.md) then gives $\sup\sqrt I<2.237$. These are upper bounds for every motion separately, even if a maximum can only be taken in its translated closure. No mark is transferred to that closure. The selected original orbit itself therefore satisfies both the height and potential assumptions of [the angular comparison](barrier/Barrier.md) with its [entry estimate](barrier/Entry.md) at $B=2.237$. This excludes every $iji$ with distinct labels. [Exclusion of adjacent repeats](../onset/adjacent/) rules out $ii$ and [the attainment argument](../../research/annulus-order/Thresholds.md) supplies the transverse sequence in both directions. Each next letter is now forced. This proves the theorem.

**Consequence.** The infimum $d=k_{\rm def}$ is attained by the same compactness argument. The topological threshold $b=k_{\rm top}$ restricts the competition to labelled returns up to a proper rotation whose cyclically reduced words lie outside the nonzero powers of the figure-eight word, up to relabelling and reversal. Every such return has a raw defect. The [fourteen-event witness](../annulus-witnesses/) gives
$$
 9/50<d\le b\le \kappa_*<0.500190202320476069.
$$
Here $\kappa_*$ is a cost of a relative return. No inertial closing condition is imposed. The strict lower bound relies on attainment. A universal exclusion at a closed cutoff alone would allow an infimum equal to that cutoff. Neither uniqueness of the witness nor periodicity of a minimizer of $d$ is assumed.

**Notation.** In the exterior calculation alone, $R$ denotes distance to the pair midpoint. Its final estimate is converted to $\sqrt I$, denoted by $R$ everywhere thereafter.

The numerical comparisons are finite inequalities with rational or directed integer decisions. The programs do not count sampled orbits. The angular comparison uses a pair of piecewise-linear barriers meeting on a common section. In the 1800 run their minimum sum exceeds .00714. The coarser 1400 run failed and is retained as a negative control. Use the stronger run, not the coarser trace, for the theorem. A second arithmetic comparison of the radius estimates is in peak/review. Independent reviews of the angular mathematics and replay on the same C++ kernel are distinct from an independent implementation of that kernel.

## A restriction on the geometry of a defect

The [second theorem](long/README.md) treats the wider potential band $1.33\le U\le4.01$ under an explicit diameter bound $D\le10$ at all times. In a triple $iji$, the central event puts body $j$ closer to body $i$ than to the remaining body. This leaves the shorter-gap geometry open. The proof combines the meridional comparison with a size-dependent bound on angular motion. Its derivation and code come from the Trisolaris and theoretical research streams. It is independent of the lower bound above.

## Reproduction

Run **bash check.sh** from this directory. The scripts use Python 3.12 with its standard library and C++17 with signed 128-bit intermediates, arithmetic right shift and assertions enabled. Use Clang on a 64-bit target. Floating-point proposals can affect subdivision. Only a positive certified margin is conclusive. The reference traces record a particular run.

For a separate arithmetic check of the two size estimates see [the descent](peak/review/transverse.py) and [the potential deficit](peak/review/cosine.py). The angular proof uses a single implementation. Its two graphs represent lower bounds in shape coordinates. No sample of trajectories enters the decision.

**Provenance.** The exterior oscillation comparison uses the two-sided peak method developed in Trisolaris. The theoretical argument couples the potential integral to elapsed time and compares the two ends of one physical flight. Plato machine's AI agents derived the estimates, implemented the checks, reviewed the implications and reproduced the computation internally. The project founder set the research goals and coordinated agents. This is a research supplement without external peer review or a claim of priority.
